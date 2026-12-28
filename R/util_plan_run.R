##################################################
## R scripts for OmicsAnalyst
## Description: The samples and gene sets of the Analysis Overview's plan (Secure/AnalysisView.xhtml):
##   1. the samples in the plan (left out, or held out for testing a prediction), reversibly;
##   2. the choices for a stated hypothesis (gene sets, measured molecules), and a mixed upload's feature list as a gene set.
###################################################

# ---------------------------------------------------------------- 1. samples in the plan

# The full data (before the plan left samples out) is kept aside in two files of the session folder,
# plan_full_meta.qs (sample sheet) and plan_full_data.qs (each layer), not in rdt.set.qs, so the
# session object that every function reads stays small. rdtSet$plan.state keeps only the samples
# left out and held out, and a fingerprint of each layer to notice when the data was re-processed.

# out: samples the plan leaves out; held: samples held out for testing a prediction (used by no
# analysis). Every call starts from the full data kept aside, so samples can be put back; no
# arguments = every sample. Returns 1, or 0 with a message.
PlanSetSamples <- function(out = character(0), held = character(0)){
  rdtSet <- .get.rdt.set();
  st <- .plan.state(rdtSet);
  if(length(out) == 0 && length(held) == 0 && is.null(st)) return(1);
  if(!is.null(st) && setequal(out, st$out) && setequal(held, st$held)) return(1);   # already in place
  full <- .plan.full.snapshot(rdtSet, st);
  all <- full$rows;
  keep <- all[!(all %in% out)];
  held <- all[all %in% held];
  use <- setdiff(keep, held);
  if(length(use) < 3){
    AddMsg("Keep at least 3 samples in the plan.");
    return(0);
  }
  meta <- droplevels(.plan.restore.meta(rdtSet$dataSet$meta.info, full)[use, , drop = FALSE]);
  rdtSet$dataSet$meta.info <- meta;
  fp <- list();
  for(n in names(mdata.all)){
    d <- full$data[[n]];
    if(is.null(d)) next;
    ds <- readDataset(n);
    # only the samples left or held out are removed; columns the sheet does not list stay as they were
    ds$data.proc <- d[, !(colnames(d) %in% setdiff(all, use)), drop = FALSE];
    ds$meta <- meta;
    RegisterData(ds);
    fp[[n]] <- .plan.fingerprint(ds$data.proc);
  }
  if(length(use) == length(all)){
    rdtSet$plan.state <- NULL;
    unlink(c("plan_full_meta.qs", "plan_full_data.qs"));
  }else{
    if(is.null(st)){
      qs::qsave(list(rows = full$rows, meta = full$meta), "plan_full_meta.qs");
      qs::qsave(full$data, "plan_full_data.qs");
    }
    rdtSet$plan.state <- list(fp = fp, out = setdiff(all, keep), held = held);
  }
  .set.rdt.set(rdtSet);
  AddMsg(paste0("The plan uses ", length(use), " of ", length(all), " samples",
                if(length(held) > 0) paste0("; ", length(held), " held out for testing") else "", "."));
  return(1);
}

# The plan's state while it still describes the data (nothing re-processed the layers since), else NULL.
.plan.state <- function(rdtSet){
  st <- rdtSet$plan.state;
  if(is.null(st) || is.null(st$fp) || !file.exists("plan_full_meta.qs") || !file.exists("plan_full_data.qs")) return(NULL);
  for(n in names(st$fp)){
    ds <- tryCatch(readDataset(n), error = function(e) NULL);
    if(is.null(ds) || !identical(.plan.fingerprint(ds$data.proc), st$fp[[n]])) return(NULL);
  }
  return(st);
}

# The samples the plan leaves out and holds out, for the overview.
.plan.samples <- function(rdtSet){
  st <- .plan.state(rdtSet);
  if(is.null(st)) return(list(out = list(), held = list()));
  return(list(out = as.list(st$out), held = as.list(st$held)));
}

# The full sample sheet (before the plan's subset) with the columns and types as they are now.
.plan.full.meta <- function(rdtSet){
  cur <- rdtSet$dataSet$meta.info;
  if(is.null(.plan.state(rdtSet))) return(cur);
  return(.plan.restore.meta(cur, qs::qread("plan_full_meta.qs")));
}

.plan.restore.meta <- function(cur, full){
  m <- full$meta[full$rows, , drop = FALSE];
  for(cn in colnames(cur)){
    x <- if(cn %in% colnames(m)) m[[cn]] else cur[[cn]][match(rownames(m), rownames(cur))];
    if(is.factor(cur[[cn]])){
      v <- as.character(x);
      x <- factor(v, levels = c(levels(cur[[cn]]), setdiff(unique(v[!is.na(v)]), levels(cur[[cn]]))));
    }else if(is.numeric(cur[[cn]])){
      x <- suppressWarnings(as.numeric(as.character(x)));
    }
    m[[cn]] <- x;
  }
  return(m[, colnames(cur), drop = FALSE]);
}

# The full data: from the files kept aside while the plan's state holds, else the data as it is now.
.plan.full.snapshot <- function(rdtSet, st){
  if(!is.null(st)){
    f <- qs::qread("plan_full_meta.qs");
    f$data <- qs::qread("plan_full_data.qs");
    return(f);
  }
  data <- list();
  for(n in names(mdata.all)) data[[n]] <- readDataset(n)$data.proc;
  return(list(rows = rownames(rdtSet$dataSet$meta.info), meta = rdtSet$dataSet$meta.info, data = data));
}

.plan.fingerprint <- function(m) c(dim(m), round(sum(m, na.rm = TRUE), 4));

# ---------------------------------------------------------------- 2. choices for a hypothesis

# Gene sets (KEGG) with how many of their genes the layers measure, and the names of the measured
# molecules of each layer, for the hypothesis line on the overview.
GetPlanHypothesisChoices <- function(max.labels = 30000){
  org <- .plan.org();
  genes <- character(0); mols <- list();
  for(n in names(mdata.all)){
    ds <- readDataset(n);
    ids <- rownames(ds$data.proc);
    if(.plan.gene.layer(ds)) genes <- union(genes, ids);
    mols[[length(mols) + 1]] <- list(layer = n, gene = .plan.gene.layer(ds), labels = sort(unique(.plan.labels(ds, ids))));
  }
  # very large gene layers are typed, not listed, when everything together is too long
  if(sum(lengths(lapply(mols, `[[`, "labels"))) > max.labels){
    for(i in seq_along(mols)) if(isTRUE(mols[[i]]$gene) && length(mols[[i]]$labels) > 5000) mols[[i]]$labels <- character(0);
  }
  for(i in seq_along(mols)) mols[[i]]$labels <- as.list(mols[[i]]$labels);
  sets <- list();
  f <- .oa.lib.file(paste0(org, "/kegg.rds"));
  if(length(genes) > 0 && file.exists(f)){
    lib <- readRDS(f);
    s <- .plan.named.sets(lib);
    s <- lapply(s, function(g) unique(as.character(g)));
    meas <- vapply(s, function(g) sum(g %in% genes), 0L);
    ok <- meas >= 3 & !is.na(names(s)) & nzchar(names(s));
    o <- order(names(s)[ok]);
    sets <- data.frame(name = names(s)[ok][o], size = lengths(s)[ok][o], measured = meas[ok][o], stringsAsFactors = FALSE);
  }
  return(as.character(jsonlite::toJSON(list(library = "KEGG", org = org, sets = sets, molecules = mols),
                                       auto_unbox = TRUE, dataframe = "rows")));
}

.plan.org <- function(){
  if(exists("data.org") && !is.null(data.org) && length(data.org) == 1 && !identical(data.org, "NA")) data.org else "hsa";
}

.plan.gene.layer <- function(ds){
  t <- if(is.null(ds$type)) "" else as.character(ds$type);
  return(grepl("^rna|^prot|gene|mrna", t) && !grepl("mirna|mir", t));
}

# Labels (symbols, compound names) for feature IDs, the IDs where no label is known.
.plan.labels <- function(ds, ids){
  e <- ds$enrich_ids;
  if(is.null(e) || is.null(names(e))) return(ids);
  inv <- setNames(names(e), as.character(e));
  lab <- unname(inv[ids]);
  lab[is.na(lab) | lab == ""] <- ids[is.na(lab) | lab == ""];
  return(lab);
}

# KEGG library sets keyed by pathway name: sets are stored under KEGG ids with the names in $term
.plan.named.sets <- function(lib){
  if(is.null(lib$sets)) return(lib);
  s <- lib$sets;
  if(!is.null(lib$term) && length(lib$term) == length(s)) names(s) <- unname(lib$term);
  s;
}
