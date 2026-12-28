##################################################
## R scripts for OmicsAnalyst
## Description: Related to meta-data
## Author: Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

# The app's group order: control-like groups first (the reference of the default comparison, the first box in plots),
# the others kept in their order. Whole words, after make.names: Healthy.control, Wild.type, WT, None, Pre, Day_0, but not Abnormal,
# Controlled or Post.
.ctrl.re <- "(^|[^a-z])(controls?|ctrl|ctl|hc|healthy|normal|none|baseline|pre|before|placebo|vehicle|dmso|untreated|unstimulated|uninfected|unexposed|mock|sham|wt|wild[._ ]?type|reference|(day|week|wk|month|time|t|d)[._ ]?0+(?![0-9]))([^a-z]|$)";   # and time zero: Day_0, T0 (not T01)
.ctrl.first <- function(lv){ ctl <- grepl(.ctrl.re, tolower(lv), perl = TRUE); c(lv[ctl], lv[!ctl]) }

ReadMetaDataFile <- function(metafilename){
  reductionSet <- .get.rdt.set();
  res <- .readMetaData(metafilename,"", "false");
  if (is.null(res)) return(0);   # not read: msg.vec says why
  res$meta.info <- removeXPrefix(res$meta.info);
  meta.types <- rep("disc", ncol(res$meta.info));
  meta.types[res$cont.inx] <- "cont";
  names(meta.types) <- colnames(res$meta.info);
  reductionSet$dataSet$meta.types <- meta.types;
  reductionSet$dataSet$meta.status <- rep("OK", ncol(res$meta.info) );
  reductionSet$dataSet$cont.inx <- res$cont.inx;
  reductionSet$dataSet$disc.inx <- res$disc.inx;
  reductionSet$dataSet$meta.info <- res$meta.info;  
  reductionSet$dataSet$meta.raw <- res$raw;
  reductionSet$dataSet$meta.parsed <- res$parsed;
  reductionSet$dataSet$meta.log <- character(0);   # the columns now log2 (named <column>_log2)
  # a skewed positive measurement (a few very high values, as CRP or ferritin often have) is log2-transformed, so a few
  # samples do not drive its correlations; the column list on the upload page switches it off
  for (nm in names(meta.types)[meta.types == "cont"])
    if (.meta.skewed(suppressWarnings(as.numeric(res$raw[[nm]])))) reductionSet$dataSet <- .meta.set.col(reductionSet$dataSet, nm, "cont", TRUE);
  lg <- reductionSet$dataSet$meta.log;
  if (length(lg)) {
    msg.vec <<- paste(msg.vec, sprintf("<b>%s</b>: skewed (a few very high values), so log2-transformed and renamed %s; undo it in the column list of the Data check.",
                                       paste(lg, collapse = ", "), paste0(lg, "_log2", collapse = ", ")));
    res$check.bool <- max(res$check.bool, 2);
  }
  .set.rdt.set(reductionSet)
  return(res$check.bool);
}

# A column of numbers as people type them: "<0.5" (below a detection limit: half of it), ">100" (that value), one unit
# after the numbers ("12 mg/L"), decimal commas ("1,5") or thousands separators ("1,250"). NULL when the column already
# is numbers, is text after all, or would be group codes (.meta.codes: "0 weeks", "12 weeks" stay as written; codes = FALSE
# for a phenome file, whose columns are measurements); else the entries as numbers ("NA" kept) and a note of what changed.
.meta.num.parse <- function(x, nm, codes = TRUE){
  ok <- x != "NA"; v <- trimws(x[ok]);
  if (!length(v) || !anyNA(suppressWarnings(as.numeric(v)))) return(NULL);
  lt <- grepl("^(<|<=|\u2264)", v); gt <- grepl("^(>|>=|\u2265)", v);
  v <- trimws(sub("^(<=|>=|<|>|\u2264|\u2265)", "", v));
  num <- sub("^(-?[0-9.][0-9.,]*([eE][-+]?[0-9]+)?).*$", "\\1", v);
  unit <- unique(trimws(substring(v, nchar(num) + 1))); unit <- unit[unit != ""];
  if (length(unit) > 1 || (length(unit) && !grepl("^[[:alpha:]%\u00b5\u03bc]", unit))) return(NULL);   # two units, or not a unit
  why <- character(0);
  if (any(grepl(",", num))) {
    if (all(grepl("^-?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]+)?$", num[grepl(",", num)]))) { num <- gsub(",", "", num); why <- "thousands separators removed" }
    else if (!any(grepl(".", num, fixed = TRUE)) && all(grepl("^-?[0-9]*,[0-9]+$", num[grepl(",", num)]))) { num <- chartr(",", ".", num); why <- "decimal commas read as points" }
    else return(NULL);
  }
  n <- suppressWarnings(as.numeric(num));
  if (anyNA(n) || (codes && .meta.codes(n, nm))) return(NULL);
  n[lt] <- n[lt] / 2;
  why <- c(if (any(lt)) sprintf("%d below a detection limit (such as %s) set to half of it", sum(lt), x[ok][lt][1]),
           if (any(gt)) sprintf("%d above one (such as %s) set to it", sum(gt), x[ok][gt][1]),
           if (length(unit)) sprintf("unit %s removed", unit), why);
  x[ok] <- as.character(n);
  list(x = x, note = paste(why, collapse = "; "));
}

# Numbers that are group codes rather than measurements: whole numbers, each value repeated, and 12 or fewer of them or
# a name that says so (batch, visit, dose, subject ...).
.meta.codes <- function(x, nm){
  v <- suppressWarnings(as.numeric(as.character(x[as.character(x) != "NA"])));
  length(v) > 0 && !anyNA(v) && all(v == round(v)) && min(table(v)) >= 2 &&
    (length(unique(v)) <= 12 || grepl("batch|plate|run|lane|group|cluster|class|type|arm|site|cent(er|re)|time|visit|day|week|month|year|dose|stage|grade|subject|patient|participant|donor|individual|(^|[^a-z])ids?([^a-z]|$)", nm, ignore.case = TRUE));
}

# A measurement worth log2: positive, 10 or more values, and skewed to the right (skewness over 1).
.meta.skewed <- function(v){
  v <- v[!is.na(v)];
  length(v) >= 10 && min(v) > 0 && stats::sd(v) > 0 && mean((v - mean(v))^3) / mean((v - mean(v))^2)^1.5 > 1;
}

# Rebuilds metadata column cur of dataSet ds from its entries as read (ds$meta.raw) as groups ("disc", named as the
# reader names groups) or numbers ("cont", log2 when log, renamed <column>_log2); the new ds, or a message why not.
# shortcut: the layers' own copies (dataSet$meta) are refreshed by Proceed (SanityCheckMeta), so edit before it
.meta.set.col <- function(ds, cur, type, log = FALSE){
  i <- match(cur, colnames(ds$meta.info)); orig <- if (sub("_log2$", "", cur) %in% ds$meta.log) sub("_log2$", "", cur) else cur;
  if (is.na(i) || !orig %in% colnames(ds$meta.raw)) return(paste("No metadata column", cur));
  x <- as.character(ds$meta.raw[[orig]])[match(rownames(ds$meta.info), rownames(ds$meta.raw))]; x[is.na(x)] <- "NA";
  ok <- x != "NA";
  if (type == "disc") {
    if (!anyDuplicated(x[ok])) return(paste(orig, "has a different value for every sample: it cannot group them."));
    x[ok] <- .grp.names(x[ok]); f <- factor(x); f <- factor(f, levels = .ctrl.first(levels(f)));
    col <- removeXPrefix(data.frame(v = f))$v; log <- FALSE;
  } else {
    n <- suppressWarnings(as.numeric(x));
    if (anyNA(n[ok])) return(paste(orig, "has entries that are not numbers."));
    if (log && any(n[ok] <= 0)) return(paste(orig, "has zero or negative values: no log2."));
    if (log) x[ok] <- as.character(signif(log2(n[ok]), 6));
    col <- factor(x, levels = unique(x));   # as the reader keeps numbers (ClearFactorStrings)
  }
  nm <- if (log) paste0(orig, "_log2") else orig;
  ds$meta.info[[i]] <- col; colnames(ds$meta.info)[i] <- nm;
  for (k in c("meta.types", "cont.inx", "disc.inx")) names(ds[[k]])[i] <- nm;
  ds$meta.types[i] <- type; ds$cont.inx[i] <- type == "cont"; ds$disc.inx[i] <- type == "disc";
  ds$meta.log <- union(setdiff(ds$meta.log, orig), if (log) orig);
  ds;
}

# The upload page's column list: a column as groups or numbers, log2 or not (.meta.set.col). 1, or 0 with msg.vec.
SetMetaColumn <- function(colNm, type, log = "false"){
  rdtSet <- .get.rdt.set();
  ds <- .meta.set.col(rdtSet$dataSet, colNm, type, identical(as.character(log), "true"));
  if (is.character(ds)) { msg.vec <<- ds; return(0) }
  rdtSet$dataSet <- ds; .set.rdt.set(rdtSet);
  return(1);
}

# One row per metadata column for that list: its name as read, type, missing entries, groups or range, log2, whether
# numbers / log2 are possible, the skewness and what the reader changed.
.meta.sheet <- function(ds){
  if (is.null(ds$meta.raw)) return(list());
  lapply(seq_along(ds$meta.info), function(i){
    cur <- colnames(ds$meta.info)[i]; orig <- if (sub("_log2$", "", cur) %in% ds$meta.log) sub("_log2$", "", cur) else cur;
    x <- as.character(ds$meta.raw[[orig]])[match(rownames(ds$meta.info), rownames(ds$meta.raw))]; x[is.na(x)] <- "NA";
    ok <- x != "NA"; n <- suppressWarnings(as.numeric(x[ok])); num <- length(n) > 0 && !anyNA(n);
    list(name = cur, orig = orig, type = unname(ds$meta.types[i]), missing = sum(!ok), n = length(x),
         groups = length(unique(x[ok])), range = if (num) I(signif(range(n), 4)) else NULL, log = orig %in% ds$meta.log,
         canNum = num, canLog = num && all(n > 0), skew = if (num && length(n) > 2 && stats::sd(n) > 0) round(mean((n - mean(n))^3) / mean((n - mean(n))^2)^1.5, 1) else NULL,
         note = if (is.null(ds$meta.parsed[[orig]])) "" else ds$meta.parsed[[orig]]);
  });
}

GetPrimaryMeta <- function(){
    rdtSet <- .get.rdt.set();
    return(colnames(rdtSet$dataSet$meta.info)[1]);
}

GetMetaDims <- function(){
  rdtSet <- .get.rdt.set();
  dm <- dim(rdtSet$dataSet$meta.info);
  return(dm);
} 

GetUniqueMetaNames <-function(metadata){
  rdtSet <- .get.rdt.set();
  data.type <- rdtSet$dataSet[["meta.types"]][metadata];

  if(is.null(data.type)){
    data.type <- "disc";
  }

  if(data.type == "cont"){
    return("--- NA ---");
  } else {
    return(levels(as.factor(rdtSet$dataSet$meta.info[,metadata])));
  }
}

# note, try to use the fread, however, it has issues with 
# some windows 10 files "Line ending is \r\r\n. .... appears to add the extra \r in text mode on Windows"
# in such as, use the slower read.table method
.readDataTable <- function(fileName){
  infoSet <- readSet(infoSet, "infoSet");
  msgSet <- infoSet$msgSet; 
  if(length(grep('\\.zip$',fileName,perl=TRUE))>0){
    fileName <- unzip(fileName);
    if(length(fileName) > 1){
      # test if "__MACOSX" or ".DS_Store"
      osInx <- grep('MACOSX',fileName,perl=TRUE);
      if(length(osInx) > 0){
        fileName <- fileName[-osInx];
      }
      dsInx <- grep('DS_Store',fileName,perl=TRUE);
      if(length(dsInx) > 0){
        fileName <- fileName[-dsInx];
      }
      dat.inx <- grep(".[Tt][Xx][Tt]$", fileName);
      if(length(dat.inx) != 1){
        msg.vec <<- "More than one text files (.txt) found in the zip file.";
        return(NULL);
      }
    }
  }
  dat <- try(data.table::fread(fileName, header=TRUE, check.names=FALSE, data.table=FALSE));
  rm.inx <- apply(dat,2,function(x){all(is.na(x))});
  dat <- dat[,!rm.inx];
  if(class(dat) == "try-error"){
    #try to use "tr" to remove double return characters
    trFileName <- paste("tr -d \'\\r\' <", fileName);
    dat <- try(data.table::fread(trFileName, header=TRUE, check.names=FALSE, data.table=FALSE));
    if(class(dat) == "try-error"){
      print("Using slower file reader ...");
      formatStr <- substr(fileName, nchar(fileName)-2, nchar(fileName))
      if(formatStr == "txt"){
        dat <-try(read.table(fileName,header=TRUE,comment.char = "", check.names=F, as.is=T));
      }else{ # note, read.csv is more than read.table with sep=","
        dat <-try(read.csv(fileName,header=TRUE,comment.char = "", check.names=F, as.is=T));
      }  
    }
  }
  if(class(dat) == "try-error"){
    msg.vec <<- "Failed to read the data table! Please check your data format.";
    return(NULL);
  }
  
  # need to remove potential empty columns
  dat <- dat[!sapply(dat, function(x) all(x == "" | is.na(x)))];
  return(dat);
}

# Group names R can use (make.names), readable and still different: "CD4+" and "CD4-" are CD4.pos and CD4.neg (both were
# "CD4."), "<5" and ">5" lt.5 and gt.5, "Drug (10 \u00b5M)" Drug.10.uM. A valid name stays as it is.
.grp.names <- function(x) {
  x <- as.character(x); u <- unique(x); n <- make.names(u); bad <- n != u & nzchar(trimws(u));
  v <- u[bad];
  v <- gsub("<=|\u2264", " le ", v); v <- gsub(">=|\u2265", " ge ", v); v <- gsub("<", " lt ", v, fixed = TRUE); v <- gsub(">", " gt ", v, fixed = TRUE);
  v <- gsub("(?<=[[:alnum:]])\\+(?=$|[^[:alnum:][:space:]])|(?<=[[:alnum:]])\\+(?=\\s+[[:alnum:]]*$)", " pos", v, perl = TRUE);
  v <- gsub("(?<=[[:alnum:]])[-\u2212](?=$|[/,;])", " neg", v, perl = TRUE);
  v <- gsub("[\u00b5\u03bc]", "u", v);
  v <- sub("\\.$", "", gsub("\\.{2,}", ".", make.names(trimws(v))));
  n[bad] <- v; n[bad] <- make.unique(c(n[!bad], n[bad]), sep = "_")[sum(!bad) + seq_len(sum(bad))];
  n[match(x, u)];
}

# Sample names as ReadOmicsDataFile cleans them (CleanNames "sample_name", without make.unique).
.clean.smpl.nms <- function(x) gsub("[^[:alnum:]./_-]", "", x)

.readMetaData <- function(metafileName,datOrig,metaContain) {
  infoSet <- readSet(infoSet, "infoSet");
  msgSet <- infoSet$msgSet; 
  na.msg <- na.msg1 <- "";
  parsed <- list();   # per column, what .meta.num.parse changed

  if(is.null(msg.vec)){
    msg <-""
  }else{
    msg <- msg.vec;
  }

  #any warning or error, 0 error, 1 success, 2 warning
  check.bool <- 1;
  if(metaContain=="true"){
    meta.info <- list();
    # look for #CLASS, could have more than 1 class labels, store in a list
    cls.inx <- grep("^#CLASS", datOrig[,1]);
    if(length(cls.inx) > 0){ 
      for(i in 1:length(cls.inx)){
        inx <- cls.inx[i];
        cls.nm <- substring(datOrig[inx, 1],2); # discard the first char #
        if(nchar(cls.nm) > 6){
          cls.nm <- substring(cls.nm, 7); # remove class
        }
        if(grepl("[[:blank:]]", cls.nm)){
          cls.nm<- gsub("\\s+","_", cls.nm);
          msg <- c(msg, " Blank spaces in group names are replaced with underscore '_'! ");
        }
        cls.lbls <- as.character(unlist(datOrig[inx, -1]));
        # test NA
        na.inx <- is.na(cls.lbls);
        cls.lbls[na.inx] <- "NA";
        cls.lbls <- ClearFactorStrings(cls.lbls);
        meta.info[[cls.nm]] <- cls.lbls;
      }
    }else{
      msg.vec <<-"No metadata labels #CLASS found in your data!";
      return(NULL);
    }
    
    meta.info <- data.frame(meta.info);
    rownames(meta.info) = .clean.smpl.nms(colnames(datOrig)[-1])
  }else{ # metadata input as an individual table
    why <- tryCatch(TidyUploadFile(metafileName), error = function(e) { print(e); "" });
    if (nzchar(why)) { msg.vec <<- why; return(NULL) }
    mydata <- try(data.table::fread(metafileName, header=TRUE, check.names=FALSE, data.table=FALSE));
    if(class(mydata) == "try-error"){
      msg.vec <<- "Failed to read the metadata table! Please check your data format.";
      return(NULL);
    }
 
    mydata[is.na(mydata)] <- "NA";
    # numbers as people type them (.meta.num.parse), before ClearFactorStrings: it reads a column whose entries all start
    # with a digit as numbers, so "12 mg/L" or "1,5" became missing
    for (j in seq_len(ncol(mydata))[-1]) {
      p <- .meta.num.parse(as.character(mydata[[j]]), colnames(mydata)[j]);
      if (!is.null(p)) { mydata[[j]] <- p$x; parsed[[gsub("\\s+", "_", colnames(mydata)[j])]] <- p$note }
    }
    # the first column holds the sample names, whatever its header (#NAME in the examples)
    smpl_nm<-mydata[,1];
    smpl_var<-colnames(mydata[-1]);
    # covert to factor
    mydata <-data.frame(lapply(1:ncol(mydata),function(x){
      mydata[,x]=unlist(ClearFactorStrings(mydata[,x]))
    }));
 
    mydata <- mydata[,-1,drop=F]; # converting to character matrix as duplicate row names not allowed in data frame.
    if(nrow(mydata)==1){
      msg.vec <<- "Only one sample in the dataset or the metadata file must be transposed!";

      return(NULL);
    }
    # cleaned like the data tables' sample names (CleanNames), so the two still match
    smpl_nm <- .clean.smpl.nms(smpl_nm);
    if(anyDuplicated(smpl_nm)){
      msg.vec <<- paste("The metadata's first column must hold the sample names, one row per sample; repeated:", paste(head(unique(smpl_nm[duplicated(smpl_nm)]), 5), collapse = ", "));
      return(NULL);
    }
    rownames(mydata) <- smpl_nm;
    colnames(mydata) <- smpl_var;
    
    #Check group label names for spaces and replace with underscore
    meta.info <- data.frame(mydata,check.names=FALSE);
    if(any(grepl("[[:blank:]]", names(meta.info)))){
      names(meta.info) <- gsub("\\s+","_", names(meta.info));
      na.msg1 <- c(na.msg1, "Blank spaces in group names are replaced with underscore '_'");
    }
    
  }
  # a column of numbers with a few other entries (under 5%: a stray note, "n.d.") is numeric: those entries become missing
  notes <- sprintf("<b>%s</b>: %s.", names(parsed), gsub("<", "&lt;", unlist(parsed), fixed = TRUE));   # "(such as <0.1)" in HTML
  for (nm in names(meta.info)) {
    x <- as.character(meta.info[[nm]]); bad <- x != "NA" & is.na(suppressWarnings(as.numeric(x)));
    if (any(bad) && sum(bad) < 0.05 * sum(x != "NA")) {
      notes <- c(notes, sprintf("<b>%s</b>: %d %s not a number (%s), set to missing.", nm, sum(bad),
                                if (sum(bad) > 1) "values are" else "value is", gsub("<", "&lt;", paste(substr(unique(x[bad]), 1, 30), collapse = ", "), fixed = TRUE)));
      x[bad] <- "NA"; meta.info[[nm]] <- x;
    }
  }
  # a column with a different value for every sample is an ID (patient, barcode, another name): it cannot group or
  # pair samples, and first it would become the primary factor. Text, or whole numbers under an ID-like name (other
  # numbers without repeats are measurements: age, BMI, injection order)
  is.id <- vapply(names(meta.info), function(nm) { x <- as.character(meta.info[[nm]]); x <- x[x != "NA"];
    num <- suppressWarnings(as.numeric(x));
    length(x) > 0 && !anyDuplicated(x) && (any(is.na(num)) ||
      (all(num == round(num)) && grepl("(^|[^a-z])ids?([^a-z]|$)|patient|subject|participant|donor|individual|sample|barcode", nm, ignore.case = TRUE)))
  }, logical(1));
  if (any(is.id) && !all(is.id)) {
    notes <- c(notes, paste0("<b>", paste(names(meta.info)[is.id], collapse = ", "), "</b> ", if (sum(is.id) > 1) "have" else "has",
                             " a different value for every sample (an ID): left out of the metadata."));
    meta.info <- meta.info[, !is.id, drop = FALSE];
  }
  # text columns are factors even with a one-sample group (the low-replicate check below warns; they used to be left
  # out when the file had a numeric column); numbers are factors only when every value repeats
  # numbers are groups only when they look like codes (.meta.codes); a measurement whose values repeat (each person's
  # age or BMI over visits) stays a number: it used to become groups named X28.24
  disc.inx <- !GetNumbericalInx(meta.info) | vapply(names(meta.info), function(nm) .meta.codes(meta.info[[nm]], nm), TRUE);
  # the entries as read (cleaned, before the group names below and log2): the upload page's column list rebuilds a column from them
  raw <- data.frame(lapply(meta.info, as.character), row.names = rownames(meta.info), check.names = FALSE);

  # make sure categorical metadata are valid names
  if(class(meta.info[,disc.inx]) == "data.frame"){
    meta.info[,disc.inx] <- apply(meta.info[,disc.inx], 2, function(x){x[x != "NA"] = .grp.names(x[x != "NA"]); return(x)});
    meta.info[,disc.inx] <- lapply(meta.info[,disc.inx], function(x){ x <- factor(x); factor(x, levels = .ctrl.first(levels(x))) });
  }else{
    x <- meta.info[,disc.inx];
    lv <- if (is.factor(x)) levels(x) else unique(as.character(x));   # the file's order: the reference group
    rn <- function(v) { v <- as.character(v); v[v != "NA"] <- .grp.names(v[v != "NA"]); v };
    # renamed in place on the factor, values such as Wild-type (-> Wild.type) became NA
    meta.info[,disc.inx] <- droplevels(factor(rn(x), levels = .ctrl.first(unique(rn(lv)))));
  }
 
  if(sum(disc.inx) == length(disc.inx)){
    na.msg <- c(na.msg,"All metadata columns are OK!")
  }else{
    bad.meta<- paste(names(disc.inx)[!disc.inx], collapse="; ");
    na.msg <- c(na.msg, paste0("<font style=\"color:red\">Detected presence of unique values in the following columns: <b>", bad.meta, "</b></font>","Please make sure the metadata is in right format! You can use meta editor to update the information !"));
  }
  
  cont.inx <- GetNumbericalInx(meta.info);
  cont.inx <- !disc.inx & cont.inx; # discrete is first
  
  rmcol <- intersect(which(!disc.inx),which(!cont.inx ))
  
  if(sum(cont.inx)>0){
    # make sure the discrete data is on the left side
    meta.info <- cbind(meta.info[,disc.inx, drop=FALSE], meta.info[,cont.inx, drop=FALSE]);
  }


  disc.inx <- disc.inx[colnames(meta.info)]
  cont.inx <- cont.inx[colnames(meta.info)]

  meta.info <- as.data.frame(meta.info);
 
  check.inx <-apply(meta.info , 2, function(x){ ( sum(is.na(x))/length(x) + sum(x=="NA")/length(x) + sum(x=="")/length(x) ) >0})
  
  init <- 1;

  cls.vec <- vector()
  lowrep.vec <- vector()
  toolow.vec <- vector();
  one.vec <- vector();

  for(i in 1:ncol(meta.info)){
      cls.lbl <- meta.info[,i];
      qb.inx <- tolower(cls.lbl) %in% c("qc", "blank");
      if(sum(qb.inx) > 0){
        cls.Clean <- as.factor(as.character(cls.lbl[!qb.inx])); # make sure drop level
      } else {
        cls.Clean <- cls.lbl;
      }
      meta.name <- colnames(meta.info)[i]
      min.grp.size <- min(table(cls.Clean));
      cls.num <- length(levels(cls.Clean));


    # checking if too many groups but a few samples in each group
      if(cls.num/min.grp.size > 3 && !tolower(meta.name) %in% c("subject", "time")){
        if(init == 1){
           isNum <- grepl("^-?[0-9.]+$", cls.Clean);
           if(all(isNum)){
             cls.vec <- c(cls.vec, meta.name)
           }else{
             if(!check.inx[i]){
             toolow.vec <- c(toolow.vec, meta.name)
             }
           }
        }
    # checking if some groups have low replicates
      } else if(min.grp.size < 3 | cls.num < 2){
        if(init == 1){
           isNum <- grepl("^-?[0-9.]+$", cls.Clean);
           if(all(isNum)){
             cls.vec <- c(cls.vec, meta.name)
           }else{
             if(!check.inx[i] && !meta.name %in% toolow.vec){
             if(cls.num < 2) one.vec <- c(one.vec, meta.name) else lowrep.vec <- c(lowrep.vec, meta.name)
             }
           }
        }
      }
    
  }

  if(length(one.vec)>0){
    msg <- paste0("<b>", paste0(one.vec, collapse=", "), "</b> has only one group: there is nothing to compare in it.");
    check.bool = 2;
  }

  if(length(toolow.vec)>0 && init == 1){
    msg <- paste0( "<b>",paste0(toolow.vec, collapse=", "),"</b>", " meta-data factors have too many groups with low replicates (less than 3) per group.");
    check.bool = 2;
   }

  if(length(lowrep.vec)>0 && init == 1){
    msg <-paste0( "<b>",paste0(lowrep.vec, collapse=", "),"</b>", " meta-data factors have some groups with low replicates (less than 3) per group.");
    check.bool = 2;
}

  if(length(notes)){
    msg <- paste(c(notes, if (check.bool == 2) msg), collapse = " ");
    check.bool = 2;
  }

  if(nrow(meta.info) < 4){
    msg <-  paste0("Less than 4 samples are detected. More samples are required!");
    check.bool = 0;
}

  msg.vec <<- paste(na.msg, msg);
  return(list(meta.info=meta.info,disc.inx=disc.inx,cont.inx=cont.inx,check.bool=check.bool,raw=raw,parsed=parsed))
}

GetPrimaryType <- function(analysis.var){
  rdtSet <- .get.rdt.set();
  primary.type <- unname(rdtSet$dataSet$meta.types[analysis.var]);
  return(primary.type);
}

GetMetaDataGroups <- function(){
  rdtSet <- .get.rdt.set();
  groups <- colnames(rdtSet$dataSet$meta.info);
  return(groups);
}

GetMetaDataStatus <- function(){
  rdtSet <- .get.rdt.set();
  res <- unname(rdtSet$dataSet$meta.status);
  return(res);
}

UpdateMetaType <-function(metadata="NA", type="disc"){
  rdtSet <- .get.rdt.set();
  rdtSet$dataSet$meta.types[metadata] = type;
  return(.set.rdt.set(rdtSet));
}

GetMetaTypes <- function(colNm="NA"){
  rdtSet <- .get.rdt.set();
  if(colNm=="NA"){
    meta.types <- rdtSet$dataSet$meta.types
  }else{
    meta.types <- rdtSet$dataSet$meta.types[colNm]
  }
  return(unname(meta.types));
}

SetMetaTypes <- function(metaTypes.vec){
  rdtSet <- .get.rdt.set();
  names(metaTypes.vec) <- colnames(rdtSet$dataSet$meta.info)
  rdtSet$dataSet$meta.types <- metaTypes.vec;
  return(.set.rdt.set(rdtSet));
}

UpdateMetaOrder <- function(metacol){
  rdtSet <- .get.rdt.set();

  meta <- rdtSet$dataSet$meta.info
  if(length(metaVec)>0 & metacol %in% colnames(meta)){
   meta[,metacol] <- factor(as.character(meta[,metacol]),levels = metaVec)
   rdtSet$dataSet$meta.info <- meta
  }else{
  msg.vec <- "The metadata column is empty! Please check your selection!"
    return(0)
  }
  .set.rdt.set(rdtSet);
  return(1)
}

# Columns that identify individuals: one added from the sample names (id.cols) or the person column the study-design
# check finds in the sheet (e.g. Subject). They pair the tests (block) and are never tested as traits.
.id.columns <- function(rdt = .get.rdt.set()){
  p <- tryCatch(.study.design.facts(rdt$dataSet$meta.info, rdt$dataSet$meta.types)$person, error = function(e) NULL);
  unique(c(rdt$dataSet$id.cols, p));
}

# The individual of each of the samples smpl (the first id column) when some individual has several of them, with the
# column's name as attribute "column"; NULL otherwise. Tests use it so an individual's samples are not counted as independent.
.person.of <- function(smpl, rdt = .get.rdt.set()){
  meta <- rdt$dataSet$meta.info; idc <- intersect(.id.columns(rdt), colnames(meta));
  if(!length(idc)) return(NULL);
  p <- as.character(meta[match(smpl, rownames(meta)), idc[1]]);
  if(anyNA(p) || !anyDuplicated(p)) return(NULL);
  structure(p, column = idc[1]);
}

GetMetaDataSmpl <- function(){
  rdtSet <- .get.rdt.set();
  return(rownames(rdtSet$dataSet$meta.info));
}

GetMetaCell <- function(ridx=1,cidx=1){
  rdtSet <- .get.rdt.set();
  return(rdtSet$dataSet$meta.info[ridx,cidx]);
}

# Note R is column as a vector, operate on row 
# will lead to different factors, need to transpose
GetMetaRow <- function(ridx=1){
  rdtSet <- .get.rdt.set();
  my.meta.info <- t(rdtSet$dataSet$meta.info);
  return(as.character(my.meta.info[, ridx])); # now column operation
}

removeXPrefix <- function(df) {
  for (col in 1:ncol(df)) {
    values <- df[[col]]
    # Check if all values start with "X"
    if (all(grepl("^X", values))) {
      df[[col]] <- sub("^X", "", values)  # Remove "X" prefix
    }
  }
  return(df)
}


UpdateMetaStatus <- function(colNm){
  rdtSet <- .get.rdt.set();
  cidx <- which(colnames(rdtSet$dataSet$meta.info)==colNm)
  old = rdtSet$dataSet$meta.types[cidx];
  if(old=="disc"){
    if(all(is.na( as.numeric(as.character(rdtSet$dataSet$meta.info[,cidx]))))){
      msg.vec <<- "Category metadata cannot be continuous data!"
      return(0)
    }
    rdtSet$dataSet$meta.types[cidx] = "cont"
    rdtSet$dataSet$disc.inx[cidx]=FALSE;
    rdtSet$dataSet$cont.inx[cidx]=TRUE;
  }else{
    if(all(!duplicated(as.character(rdtSet$dataSet$meta.info[,cidx])))){
      msg.vec <<- "No duplicates were detected! The metadata cannot be discrete!"
      return(0)
    }
    rdtSet$dataSet$meta.types[cidx] = "disc"
    rdtSet$dataSet$disc.inx[cidx]=TRUE;
    rdtSet$dataSet$cont.inx[cidx]=FALSE;
  }
  new = rdtSet$dataSet$meta.types[cidx]
  msg.vec <<- paste0("Metadata type of ",colnames(rdtSet$dataSet$meta.info)[cidx]," has been changed to ", new, " !")
  .set.rdt.set(rdtSet)
  return(1);
}

GetSampleNm <- function(ridx=1){
  rdtSet <- .get.rdt.set();
  return( rownames(rdtSet$dataSet$meta.info)[ridx]);
}

DeleteSample <- function(samplNm){
  rdtSet <- .get.rdt.set();
  rdtSet$dataSet$meta.info <- rdtSet$dataSet$meta.info[rownames(rdtSet$dataSet$meta.info)!=samplNm,,drop=F]
  sel.nms <- names(mdata.all)
  for(dataName in sel.nms){
    dataSet <- readDataset(dataName);
    dataSet$meta <-  rdtSet$dataSet$meta.info;
    dataSet$data.proc <- dataSet$data.proc[,colnames(dataSet$data.proc)!=samplNm]
  }
 
  .set.rdt.set(rdtSet);
  return(1);
}

ResetMetaTab <- function(){
  rdtSet <- .get.rdt.set();
  rdtSet$dataSet <- rdtSet$dataSet.origin

  sel.nms <- names(mdata.all)
  for(dataName in sel.nms){
    dataSet <- readDataset(dataName);
    dataSet$data.proc <- dataSet$data.proc.origin;
    dataSet$meta <- rdtSet$dataSet.origin$meta.info;
    RegisterData(dataSet)
  }
  .set.rdt.set(rdtSet);
  return(1);
}

GetDiscMetas <- function(){
  keepVec<-keepVec
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info
  if(length(keepVec)>0){
    keepidx <- which(keepVec %in% colnames(meta) ) 
    keepidx <- intersect(keepidx,which(rdtSet$dataSet$disc.inx))
  }else{
    keepidx <-  which(rdtSet$dataSet$disc.inx)
  }
  colnms<- colnames(meta)[keepidx]
  return(colnms);
}

GetMetaDataCol <- function(colnm){
  
  rdtSet <- .get.rdt.set();
 
 if(colnm=="NA"){
    cls<-levels(rdtSet$dataSet$meta.info[,1])
  }else{
  meta <- factor(rdtSet$dataSet$meta.info[,colnm])
  cls<-levels(meta)
}

  return(cls[cls!="NA"]);
}

DeleteMetaCol <- function(metaCol){
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info
  if(metaCol %in% colnames(meta)){
    idx = which(colnames(meta)==metaCol)
    rdtSet$dataSet$meta.info <- meta[,-idx,drop=F]
    rdtSet$dataSet$meta.types <- rdtSet$dataSet$meta.types[-idx]
    rdtSet$dataSet$meta.status <- rdtSet$dataSet$meta.status[-idx]
    rdtSet$dataSet$disc.inx <- rdtSet$dataSet$disc.inx[-idx]
    rdtSet$dataSet$cont.inx <- rdtSet$dataSet$cont.inx[-idx]
    if(!exists("rmMetaCol",dataSet)){
      dataSet$rmMetaCol <- vector()
    }
    dataSet$rmMetaCol <- unique(c(dataSet$rmMetaCol,metaCol))
  }
  .set.rdt.set(rdtSet);
  return(1);
}

UpdateMetaName <-  function(oldvec,newvec){
  rdtSet <- .get.rdt.set();
  idx <- which(colnames(rdtSet$dataSet$meta.info)==oldvec)
  if(length(idx)==1){
    colnames(rdtSet$dataSet$meta.info)[idx] <- 
      names(rdtSet$dataSet$disc.inx)[idx] <- names(rdtSet$dataSet$cont.inx)[idx] <-
      names(rdtSet$dataSet$meta.types)[idx] <- names(rdtSet$dataSet$meta.status)[idx] <- newvec
  }else{
    return(0)
  }
  .set.rdt.set(rdtSet);
  return(1);
}

CheckMetaNAs <- function(){
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info
  if(any(is.na(meta))|any(meta=="")|any(meta=="NA")){
    return(2)
  }else{
   return(1)
  }

}

CheckEditRes <- function(){
  
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info
  # use first column by default
  cls <- droplevels(meta[meta[,1]!="NA",1])
  # check class info
  min.grp.size <- min(table(cls));
  cls.num <- length(levels(cls));
  if(min.grp.size<2){
    msg.vec <<- paste0( "No replicates were detected for group  ",as.character(cls[which( table(cls)<2)])," in  ",colnames(meta)[1])
    return(0)
  }
  sel.nms <- names(mdata.all)
  data.list = list();
  for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i])
    dataSet$meta <- rdtSet$dataSet$meta.info;
    dataSet$data.proc <- dataSet$data.proc[,colnames(dataSet$data.proc) %in% rownames(meta)]
    dataSet$data.proc <- dataSet$data.proc[,match(rownames(meta),colnames(dataSet$data.proc))]
    dataSet$cls <- cls
    dataSet$rmidx <- which(meta[,1]=="NA")
    dataSet$min.grp.size <- min.grp.size;
    dataSet$cls.num <- cls.num;
    RegisterData(dataSet);
  }
  
  .set.rdt.set(rdtSet)
  return(1)
  }


UpdateSampInfo <-  function(rowNm,colNm,cell){
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info
  ridx <- which(rownames(meta)==rowNm)
  if(colNm==""){
    if(rowNm !=cell){
    rownames(meta)[ridx]=cell
    sel.nms <- names(mdata.all)
    data.list = list();
    for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i])
    nmidx<-which(colnames(dataSet$data.proc)==rowNm)
    colnames(dataSet$data.proc)[nmidx] <- cell
    RegisterData(dataSet);
  }
    }
  
  }else{  
    cidx<- which(colnames(meta)==colNm)
    if(cell!= as.character(meta[ridx,cidx])){
      if(cell %in% levels(meta[,cidx])){
        meta[ridx,cidx] = cell
      }else{
        levels(meta[,cidx]) <- c(levels(meta[,cidx]), cell)
        meta[ridx,cidx] = cell
      }
      meta[,cidx] <- droplevels(meta[,cidx])
    }
  }
  rdtSet$dataSet$meta.info = meta
  .set.rdt.set(rdtSet)
  return(1);
}

UpdatePrimaryMeta <- function(primaryMeta){
  rdtSet <- .get.rdt.set(); 
  meta <- rdtSet$dataSet$meta.info
  if(primaryMeta %in% colnames(meta)){
    cidx <- which(colnames(meta)==primaryMeta)
    rdtSet$dataSet$meta.info<-cbind(meta[,cidx,drop=F],meta[,-cidx,drop=F])
    rdtSet$dataSet$meta.types = c(rdtSet$dataSet$meta.types[cidx],rdtSet$dataSet$meta.types[-cidx])
    rdtSet$dataSet$disc.inx=c(rdtSet$dataSet$disc.inx[cidx],rdtSet$dataSet$disc.inx[-cidx])
    rdtSet$dataSet$cont.inx=c(rdtSet$dataSet$cont.inx[cidx],rdtSet$dataSet$cont.inx[-cidx])
  }else{
    msg.vec <- "The metadata column is empty! Please check your selection!"
    return(0)
  }
  .set.rdt.set(rdtSet);
  return(1)
}

#'Generate correlation heatmap for metadata
#'@description Plot correlation coefficients between metadata
#'@param mSetObj Input the name of the created mSetObj (see InitDataObjects)
#'@param cor.opt Meethod for computing correlation coefficient
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotMetaCorrHeatmap <- function(cor.method="univariate",cor.opt="pearson",colorGradient="", imgName="", dpi=96, imgFormat="png", interactive=F){
  imgName <- paste(imgName, "dpi", dpi, ".", imgFormat, sep="");
  dpi <- as.numeric(dpi);
  rdtSet <- .get.rdt.set();
  # the columns Harmonization moved into the Other features layer (SplitMetaOfInterest) back in, as its column table shows them
  if(!is.null(rdtSet$dataSet$meta.moved)){
    if(!exists(".meta.full", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_sheet_layer.R");
    rdtSet$dataSet <- .meta.full(rdtSet$dataSet);
  }
  metaData <- .meta.all(rdtSet)   # layers sharing only some samples: all of them

  meta.types <- rdtSet$dataSet$meta.types
  if(cor.opt == "mixed"){   # Harmonization page: any column types (.meta.assoc), ID columns left out
    metaData <- metaData[, setdiff(colnames(metaData), .id.columns(rdtSet)), drop = FALSE];
    if(ncol(metaData) < 2) return(0);
  }
  disc.inx <- which(meta.types == "disc")
  cont.inx <- which(meta.types == "cont")
  meta.num <- ncol(metaData)
 
  textSize = 4;
  if(meta.num > 25){
    w <- 24
    h <- 18
    textSize = 3.5;
  }else if(meta.num > 10){
    w <- 16
    h <- 12
  } else {
    w <- 10
    h <- 7.5
  }
  
  library(reshape2)
  load_ggplot();
  library(scales);


 color_scale <- if(colorGradient=="gbr"){
   scale_fill_gradient2(low =  "green", mid="black", high = "red", midpoint = 0,
                         limit = c(-1,1), space = "Lab", name="Correlation") 
    }else if(colorGradient == "heat"){
  scale_fill_gradientn(colors = heat.colors(10))
    }else if(colorGradient == "topo"){
      scale_fill_gradientn(colors = topo.colors(10))
    }else if(colorGradient == "gray"){
         scale_fill_gradientn(colors = c("grey90", "grey10"))
    }else if(colorGradient == "byr"){
      scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(10, "RdYlBu")))
    }else if(colorGradient == "viridis") {
          scale_fill_viridis_c(option = "viridis")
    }else if(colorGradient == "plasma") {
              scale_fill_viridis_c(option = "plasma")
    }else if(colorGradient == "npj"){
   scale_fill_gradient2(low =  "#00A087FF", mid="white", high = "#E64B35FF", midpoint = 0,
                         limit = c(-1,1), space = "Lab", name="Correlation") 
    }else if(colorGradient == "aaas"){
   scale_fill_gradient2(low =  "#4DBBD5FF", mid="white", high = "#E64B35FF", midpoint = 0,
                         limit = c(-1,1), space = "Lab", name="Correlation") 
    }else if(colorGradient == "d3"){
  scale_fill_gradient2(low =  "#2CA02CFF", mid="white", high = "#FF7F0EFF", midpoint = 0,
                         limit = c(-1,1), space = "Lab", name="Correlation") 
    }else {
        scale_fill_gradient2(low =  "blue", mid="white", high = "red", midpoint = 0,
                         limit = c(-1,1), space = "Lab", name="Correlation")
    }

 
  
  if(cor.opt == "mixed"){
    cormat <- round(.meta.assoc(metaData, meta.types), 2);
    # the same heatmap, interactive on Harmonization (oa_meta_assoc.js): the measures and each column's values, as .meta.assoc reads them
    vals <- lapply(colnames(metaData), function(cn){
      x <- as.character(metaData[[cn]]); x[x %in% c("", "NA")] <- NA;
      if(identical(unname(meta.types[cn]), "cont")) suppressWarnings(as.numeric(x)) else x;
    });
    lev <- lapply(colnames(metaData), function(cn) I(if(is.factor(metaData[[cn]])) levels(metaData[[cn]]) else character(0)));
    jsonlite::write_json(list(cols = I(colnames(metaData)), types = I(unname(as.character(meta.types[colnames(metaData)]))), r = unname(cormat),
                              ids = I(rownames(metaData)), vals = setNames(lapply(vals, I), colnames(metaData)), levels = setNames(lev, colnames(metaData))),
                         sub("dpi[0-9]+\\.[a-z]+$", "assoc.json", imgName), auto_unbox = TRUE, digits = NA, na = "null");
  }else{
  metaData[metaData == "NA"] <- NA;
  for(i in c(1:length(disc.inx))){
    metaData[,disc.inx[i]] <- as.integer(metaData[,disc.inx[i]], na.rm = TRUE);
  }

if(length(cont.inx)>0){
  for(i in c(1:length(cont.inx))){
    metaData[,cont.inx[i]] <- as.numeric(as.character(metaData[,cont.inx[i]], na.rm = TRUE));
  }
}
 
 
  if(cor.method=="univariate"){
  cormat <- round(cor(metaData, method=cor.opt, use="pairwise.complete.obs"),3);

  }else{
 library(ppcor);
     res <- pcor(metaData, method=cor.opt);
    cormat <- res$estimate;
    rownames(cormat) <-  colnames(cormat) <- colnames(metaData)
}

  }
  if(cor.opt == "mixed") color_scale$name <- "Association";   # the cells mix rho, eta and Cramer's V (the scale's own name beats labs())
  upper_tri <- get_upper_tri(cormat);
  melted_cormat <- melt(upper_tri, na.rm = TRUE);
  melted_cormat$value = signif(melted_cormat$value,3)
 
  ggheatmap <- ggplot2::ggplot(data = melted_cormat, aes(Var2, Var1, fill = value)) +
    geom_tile(color = "white")+ scale_y_discrete("Var1", position="right") +
     color_scale + theme_minimal()+ 
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.y.right = element_text(),
          legend.direction = "vertical", legend.position="left")+ coord_fixed();
  
  ggheatmap <- ggheatmap + geom_text(aes(Var2, Var1, label = value), color = "black", size = textSize);
  if(cor.opt == "mixed")   # Harmonization page: shown at the panel's width
    ggheatmap <- ggheatmap + theme(axis.text = element_text(size = 14), legend.title = element_text(size = 13));

  if(interactive){
    library(plotly);
        m <- list(
                l = 50,
                r = 50,
                b = 20,
                t = 20,
                pad = 0.5
            )

    ggp_build <- layout(ggplotly(ggheatmap), autosize = FALSE, width = 800, height = 600, margin = m)
    return(ggp_build);
  }else{
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$metadata_heatmap <- imgName;
  saveSet(infoSet);
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=imgFormat, bg="white");
  print(ggheatmap);
  dev.off();
  return(1);

  }
}

# Association of every pair of metadata columns on the samples that have both: numbers vs numbers Spearman rho (signed),
# groups vs numbers the correlation ratio eta (square root of the one-way ANOVA R2), groups vs groups Cramer's V; NA when
# a column is constant on those samples. adjust: eta and V corrected for the number of groups (by chance alone both grow
# with it): eta^2 as the one-way ANOVA's adjusted R2, V as Bergsma (2013)
.meta.assoc <- function(meta, types, adjust = FALSE){
  v <- lapply(colnames(meta), function(cn){
    x <- as.character(meta[[cn]]); x[x %in% c("", "NA")] <- NA;
    if(identical(unname(types[cn]), "cont")) suppressWarnings(as.numeric(x)) else factor(x);
  });
  a <- function(x, y){
    ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok];
    if(is.factor(x)) x <- droplevels(x);
    if(is.factor(y)) y <- droplevels(y);
    flat <- function(z) if(is.factor(z)) nlevels(z) < 2 else stats::sd(z) == 0;
    if(length(x) < 3 || flat(x) || flat(y)) return(NA_real_);
    if(is.numeric(x) && is.numeric(y)) return(stats::cor(x, y, method = "spearman"));
    if(is.factor(x) && is.factor(y)){
      tb <- table(x, y); n <- sum(tb); k <- dim(tb);
      phi2 <- unname(suppressWarnings(stats::chisq.test(tb, correct = FALSE)$statistic)) / n;
      if(adjust){ phi2 <- max(0, phi2 - prod(k - 1) / (n - 1)); k <- k - (k - 1)^2 / (n - 1) }
      return(if(min(k) > 1) sqrt(phi2 / (min(k) - 1)) else NA_real_);
    }
    if(is.factor(x)){ g <- x; z <- y }else{ g <- y; z <- x }
    e2 <- sum(tapply(z, g, function(s) length(s) * (mean(s) - mean(z))^2)) / sum((z - mean(z))^2);
    if(adjust){ if(length(z) <= nlevels(g)) return(NA_real_); e2 <- max(0, 1 - (1 - e2) * (length(z) - 1) / (length(z) - nlevels(g))) }
    sqrt(e2);
  }
  m <- diag(1, length(v)); dimnames(m) <- list(colnames(meta), colnames(meta));
  for(i in seq_along(v)) for(j in seq_len(i - 1)) m[i, j] <- m[j, i] <- a(v[[i]], v[[j]]);
  m
}

# Get lower triangle of the correlation matrix
get_lower_tri<-function(cormat){
  cormat[upper.tri(cormat)] <- NA
  return(cormat)
}

# Get upper triangle of the correlation matrix
get_upper_tri <- function(cormat){
  cormat[lower.tri(cormat)]<- NA
  return(cormat)
}
