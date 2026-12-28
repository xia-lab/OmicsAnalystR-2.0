##################################################
## R scripts for OmicsAnalyst
## Description: Study design detection for the Analysis Overview
##   (Secure/AnalysisView.xhtml). Reads the sample sheet and proposes a role
##   for each column (person, time, group, batch, trait) with its evidence.
###################################################

# person.col / time.col: "auto" detects, "none" switches the role off, any other
# value is a column the user picked. Returns JSON for AnalysisPlanBean.
GetStudyDesignFacts <- function(person.col = "auto", time.col = "auto"){
  rdtSet <- .get.rdt.set();
  # the whole study, also when the plan leaves samples out (util_plan_run.R), so they can be put back
  plan <- exists(".plan.state") && !is.null(.plan.state(rdtSet));
  meta <- if(plan) .plan.full.meta(rdtSet) else .meta.all(rdtSet);   # layers sharing only some samples: all of them
  types <- rdtSet$dataSet$meta.types;
  res <- .study.design.facts(meta, types, person.col, time.col);
  if(exists(".plan.samples")) res$plan_samples <- .plan.samples(rdtSet);
  return(as.character(jsonlite::toJSON(res, auto_unbox = TRUE, null = "null", na = "null")));
}

.study.design.facts <- function(meta, types = NULL, person.col = "auto", time.col = "auto"){
  if(is.null(meta) || ncol(meta) == 0 || nrow(meta) == 0){
    return(list(described = FALSE, n_samples = if(is.null(meta)) 0 else nrow(meta), columns = list()));
  }
  meta <- as.data.frame(meta, stringsAsFactors = FALSE);
  n <- nrow(meta);
  cols <- colnames(meta);
  vals <- lapply(cols, function(c){ v <- as.character(meta[[c]]); v[v %in% c("NA", "")] <- NA; v });
  names(vals) <- cols;

  # ---- person: values repeat, and the other columns stay constant within each value
  person <- NA; person.src <- "none"; person.vals <- NULL;
  if(person.col %in% cols){
    person <- person.col; person.src <- "user"; person.vals <- vals[[person]];
  }else if(person.col == "auto"){
    best <- NULL;
    for(c in cols){
      v <- vals[[c]];
      if(mean(is.na(v)) > 0.2) next;                      # a few blanks are QC or pool samples
      tab <- table(v); k <- length(tab);
      if(k < 3 || k >= sum(!is.na(v)) || mean(tab >= 2) < 0.5) next;   # most values repeat
      # a column with one value is constant within anything (one age, one feeding period), so it is no evidence
      others <- Filter(function(o) length(unique(na.omit(vals[[o]]))) > 1, setdiff(cols, c));
      const <- if(length(others) == 0) 0 else mean(vapply(others, function(o) .sd.const.within(vals[[o]], v), logical(1)));
      hint <- grepl("subject|patient|donor|participant|individual|person|animal|mouse|^id$|_id$|pair", c, ignore.case = TRUE);
      numeric.col <- all(!is.na(suppressWarnings(as.numeric(v))));
      if(!hint && (numeric.col || const < 0.5)) next;
      score <- (if(hint) 10 else 0) + const;
      if(is.null(best) || score > best$score) best <- list(col = c, score = score);
    }
    if(!is.null(best)){
      person <- best$col; person.src <- "sheet"; person.vals <- vals[[person]];
    }else{
      # fall back to sample names such as P01_T2 or ZJXC41N-E11
      tok <- sub("[-_. ].*$", "", rownames(meta));
      k <- length(unique(tok));
      if(!all(tok == rownames(meta)) && k >= 3 && k < n && mean(table(tok) >= 2) >= 0.5){
        person.src <- "names"; person.vals <- tok;
      }
    }
  }
  has.person <- !is.null(person.vals);

  # ---- time: changes within each person (if known) and can be put in order
  time <- NA; time.src <- "none";
  cand <- setdiff(cols, person);
  if(time.col %in% cand){
    time <- time.col; time.src <- "user";
  }else if(time.col == "auto"){
    for(c in cand){
      v <- vals[[c]]; u <- unique(v[!is.na(v)]);
      if(length(u) < 2 || length(u) > 20) next;
      # outcomes counted in days (ventilator-/hospital-free days, length of stay) are not time points
      if(grepl("free|length.?of.?stay|^los$|duration", c, ignore.case = TRUE)) next;
      # a batch (an acquisition day, a run) is no time point, whatever its values are called
      if(grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", c, ignore.case = TRUE)) next;
      timeish <- grepl("time|day|week|month|visit|hour|minute|timepoint|^tp$|exercise|stage|cycle", c, ignore.case = TRUE) ||
                 mean(grepl("base|^pre|^post|min|hour|hr|day|week|month|visit|^t[0-9]|time|first|second|third|fourth|trimester|_tri|phase|period|partum", u, ignore.case = TRUE)) >= 0.5;
      if(!timeish) next;
      if(sum(!is.na(.sd.time.rank(u))) < length(u) - 1) next;
      if(has.person && mean(tapply(v, person.vals, function(x) length(unique(x)) > 1)) < 0.5) next;
      time <- c; time.src <- "sheet"; break;
    }
  }
  time.levels <- NULL;
  if(!is.na(time)){
    u <- unique(vals[[time]][!is.na(vals[[time]])]);
    r <- .sd.time.rank(u);
    time.levels <- if(all(is.na(r))) u else u[order(r, na.last = TRUE)];
  }

  # ---- technical replicates: a tech/replicate/injection column that changes within each repeated unit.
  # The repeated unit is then a biological sample run several times, not a person.
  replicate <- NA;
  if(has.person){
    for(c in setdiff(cols, c(person, time))){
      if(!grepl("tech|replicate|injection", c, ignore.case = TRUE)) next;
      v <- vals[[c]];
      if(mean(tapply(v, person.vals, function(x) length(unique(x[!is.na(x)])) > 1)) >= 0.5){ replicate <- c; break; }
    }
  }
  unit <- if(!is.na(replicate)) "sample" else "person";

  # ---- condition: a category that changes within each person but has no order (e.g. HG and LG on each donor)
  condition <- NA; condition.levels <- NULL;
  if(has.person && is.na(time) && is.na(replicate)){
    for(c in setdiff(cols, person)){
      v <- vals[[c]]; u <- unique(v[!is.na(v)]);
      if(length(u) < 2 || length(u) > 6) next;
      if(grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", c, ignore.case = TRUE)) next;
      if(mean(tapply(v, person.vals, function(x) length(unique(x[!is.na(x)])) > 1)) < 0.5) next;
      condition <- c; condition.levels <- sort(u); break;
    }
  }

  # ---- every other column: batch, group (category) or trait (number), and at which level
  columns <- list();
  for(c in cols){
    v <- vals[[c]]; u <- unique(v[!is.na(v)]);
    num <- suppressWarnings(as.numeric(v));
    is.num <- length(u) > 0 && all(!is.na(num[!is.na(v)]));
    stored <- if(!is.null(types) && c %in% names(types)) unname(types[[c]]) else NA;
    level <- if(has.person && !identical(c, person)) (if(.sd.const.within(v, person.vals)) "person" else "sample") else NA;
    role <- if(identical(c, person)) "person" else if(identical(c, time)) "time" else
      if(identical(c, condition)) "condition" else if(identical(c, replicate)) "replicate" else
      if(length(u) < 2) "other" else
      if(grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", c, ignore.case = TRUE)) "batch" else
      if(is.num && length(u) > 6) "trait" else
      if(length(u) >= 2 && length(u) <= 12) "group" else "other";
    col <- list(name = c, role = role, level = level, stored_type = stored, numeric = is.num,
                n_values = length(u), n_missing = sum(is.na(v)));
    if(role %in% c("group", "batch", "time", "condition")){
      lv <- if(role == "time" && !is.null(time.levels)) time.levels else sort(u);
      col$levels <- as.list(lv);
      col$samples <- as.list(as.integer(vapply(lv, function(l) sum(v == l, na.rm = TRUE), numeric(1))));
      if(has.person) col$people <- as.list(as.integer(vapply(lv, function(l) length(unique(person.vals[!is.na(v) & v == l])), numeric(1))));
    }
    columns[[length(columns) + 1]] <- col;
  }

  res <- list(described = TRUE, n_samples = n, person = if(is.na(person)) NULL else person, person_source = person.src,
              time = if(is.na(time)) NULL else time, time_source = time.src, time_levels = as.list(time.levels),
              condition = if(is.na(condition)) NULL else condition, condition_levels = as.list(condition.levels),
              replicate = if(is.na(replicate)) NULL else replicate, unit = unit,
              columns = columns);
  if(has.person){
    per <- table(person.vals);
    res$n_people <- length(per);
    res$samples_per_person <- list(min = as.integer(min(per)), median = as.integer(stats::median(per)), max = as.integer(max(per)));
    if(!is.na(time)){
      res$complete_people <- as.integer(sum(tapply(vals[[time]], person.vals, function(x) all(time.levels %in% x))));
    }else if(!is.na(condition)){
      res$complete_people <- as.integer(sum(tapply(vals[[condition]], person.vals, function(x) all(condition.levels %in% x))));
    }
  }
  colvar <- if(!is.na(time)) time else if(!is.na(condition)) condition else if(!is.na(replicate)) replicate else NULL;
  col.levels <- if(!is.na(time)) time.levels else if(!is.na(condition)) condition.levels else if(!is.na(replicate)) sort(unique(vals[[replicate]][!is.na(vals[[replicate]])])) else NULL;
  res$sample_map <- .sd.sample.map(vals, n, person.vals, colvar, col.levels, columns, rownames(meta));
  return(res);
}

# One compact row per person (or per sample when people are unknown), for the study plate on the
# overview: which time/condition/replicate columns each row has, its group levels and trait values.
# ids (row labels) and samples (the sample names in each cell, "|" between several) let the user
# pick the samples of the plan on the plate; unplaced lists samples without a person (QC, pools).
.sd.sample.map <- function(vals, n, person.vals, colvar, col.levels, columns, snames = NULL){
  if(!is.null(person.vals)){
    units <- unique(person.vals[!is.na(person.vals)]);
    idx <- match(person.vals, units);
  }else{
    units <- seq_len(n); idx <- seq_len(n);
  }
  N <- length(units); keys <- as.character(seq_len(N));
  m <- list(unit = if(is.null(person.vals)) "sample" else "person", n = N);
  if(is.null(snames)) snames <- as.character(seq_len(n));
  m$ids <- as.list(if(is.null(person.vals)) snames else as.character(units));
  if(!is.null(person.vals) && !is.null(colvar)){
    v <- vals[[colvar]];
    m$cols <- as.list(col.levels);
    m$has <- lapply(seq_len(N), function(i) as.integer(col.levels %in% v[!is.na(idx) & idx == i]));
    m$samples <- lapply(seq_len(N), function(i) as.list(unname(vapply(col.levels, function(l) paste(snames[!is.na(idx) & idx == i & !is.na(v) & v == l], collapse = "|"), ""))));
  }else{
    m$samples <- lapply(seq_len(N), function(i) list(paste(snames[!is.na(idx) & idx == i], collapse = "|")));
  }
  m$unplaced <- as.list(snames[is.na(idx)]);
  groups <- list(); traits <- list();
  for(cc in columns){
    one.per.row <- is.null(person.vals) || identical(cc$level, "person");
    if(cc$role %in% c("group", "time", "condition", "batch") && !is.null(cc$levels) && length(cc$levels) <= 12 && one.per.row){
      lv <- unlist(cc$levels);
      first <- tapply(vals[[cc$name]], idx, function(x) x[!is.na(x)][1])[keys];
      groups[[cc$name]] <- list(levels = as.list(lv), idx = as.integer(match(first, lv) - 1));
    }
    if(identical(cc$role, "trait") && one.per.row){
      num <- suppressWarnings(as.numeric(vals[[cc$name]]));
      traits[[cc$name]] <- as.numeric(round(tapply(num, idx, function(x) mean(x, na.rm = TRUE))[keys], 4));
    }
  }
  m$groups <- groups; m$traits <- traits;
  return(m);
}

# Adds the person ID found in sample names (e.g. ZJXC41N from ZJXC41N-E11) as a
# metadata column, so it can be used as a blocking factor. Returns the new column name.
AddPersonColumnFromNames <- function(){
  rdtSet <- .get.rdt.set();
  meta <- rdtSet$dataSet$meta.info;
  nm <- "Person"; i <- 1;
  while(nm %in% colnames(meta)){ i <- i + 1; nm <- paste0("Person", i); }
  meta[[nm]] <- factor(make.names(sub("[-_. ].*$", "", rownames(meta))));
  rdtSet$dataSet$meta.info <- meta;
  rdtSet$dataSet$meta.types <- c(rdtSet$dataSet$meta.types, setNames("disc", nm));
  st <- rdtSet$dataSet$meta.status;
  rdtSet$dataSet$meta.status <- if(is.null(names(st))) c(st, "OK") else c(st, setNames("OK", nm));
  rdtSet$dataSet$disc.inx <- c(rdtSet$dataSet$disc.inx, setNames(TRUE, nm));
  rdtSet$dataSet$cont.inx <- c(rdtSet$dataSet$cont.inx, setNames(FALSE, nm));
  rdtSet$dataSet$id.cols <- unique(c(rdtSet$dataSet$id.cols, nm));   # identifies individuals: pairs the tests, is not a trait to test
  .set.rdt.set(rdtSet);
  msg.vec <<- paste0("Added the column ", nm, " (", nlevels(meta[[nm]]), " individuals) from the sample names.");
  return(nm);
}

# TRUE when x takes a single value within every level of by (missing values ignored)
.sd.const.within <- function(x, by){
  ok <- !is.na(x) & !is.na(by);
  if(!any(ok)) return(FALSE);
  all(tapply(x[ok], by[ok], function(z) length(unique(z)) == 1));
}

# Puts time labels in order: Baseline < 2min < 15min < 1hour < Day 2 < Week 4; First < Second < Third
.sd.time.rank <- function(v){
  v <- as.character(v);
  num <- suppressWarnings(as.numeric(sub("^[^0-9]*([0-9]+\\.?[0-9]*).*$", "\\1", v)));
  num[!grepl("[0-9]", v)] <- NA;
  unit <- ifelse(grepl("month", v, ignore.case = TRUE), 43200,
          ifelse(grepl("week|wk", v, ignore.case = TRUE), 10080,
          ifelse(grepl("day", v, ignore.case = TRUE), 1440,
          ifelse(grepl("hour|hr", v, ignore.case = TRUE), 60, 1))));
  r <- num * unit;
  ord <- c(first = 1, second = 2, third = 3, fourth = 4, fifth = 5, sixth = 6);
  for(w in names(ord)) r[is.na(r) & grepl(paste0("^", w), v, ignore.case = TRUE)] <- ord[[w]] * 1e6;
  r[grepl("base|^pre|screen|^ctrl$|^control$", v, ignore.case = TRUE) & is.na(r)] <- -1;
  r[grepl("^post", v, ignore.case = TRUE) & is.na(r)] <- 1e9;
  return(r);
}
