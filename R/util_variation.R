##################################################
## R scripts for OmicsAnalyst
## Description: "What explains the variation?" on the Analysis Overview (Secure/AnalysisView.xhtml):
##   for every omics layer and every metadata column, the share of the variation between
##   samples that the column explains (PERMANOVA R2, vegan::adonis2), adjusted for chosen covariates,
##   with a Benjamini-Hochberg FDR over every factor and layer. With several samples per individual,
##   the permutations respect the individual (.var.perm.p). The community-level screen of
##   microbiome studies (e.g. diet type explains 3.9% of species variation but none of the functions),
##   applied to any layer.
###################################################

# layers: dataset names; covs: covariate columns (adjusted for, not tested); dist.opt: auto |
# euclidean | bray; perm: permutations. Each layer uses all its own samples (.layer.data, partial
# overlap). Returns JSON for the page.
GetVariationExplained <- function(layers = character(0), covs = character(0), dist.opt = "auto", perm = 999){
  t0 <- proc.time()[["elapsed"]];
  rdtSet <- .get.rdt.set();
  meta <- .meta.all(rdtSet);
  if(length(layers) == 0) layers <- names(mdata.all);
  covs <- intersect(covs, colnames(meta));
  facs <- .var.factors(meta, covs);
  out.layers <- list(); cells <- list(); person.col <- NULL;
  set.seed(1);
  for(n in layers){
    ds <- tryCatch(readDataset(n), error = function(e) NULL);
    if(is.null(ds)) next;
    dd <- .var.distance(ds, rdtSet, dist.opt);
    if(is.null(dd)) next;
    smpl <- intersect(attr(dd$d, "Labels"), rownames(meta));
    out.layers[[length(out.layers) + 1]] <- list(name = n, label = .var.label(ds), type = ds$type, samples = length(smpl),
                                                 features = dd$features, distance = dd$name);
    own <- if(.is.clin(ds$type)) rownames(ds$data.proc) else character(0);
    person <- .person.of(smpl, rdtSet);   # NULL with one sample per individual
    if(!is.null(person)) person.col <- attr(person, "column");
    for(f in names(facs)){
      # a metadata column that is also a feature of the clinical/phenotype layer would explain itself
      if(f %in% own){ cells[[length(cells) + 1]] <- list(layer = n, factor = f, inLayer = TRUE); next; }
      r <- tryCatch(.var.permanova(dd$d, meta, smpl, f, facs[[f]], covs, perm, person), error = function(e) NULL);
      if(!is.null(r)) cells[[length(cells) + 1]] <- c(list(layer = n, factor = f), r);
    }
  }
  if(length(cells) > 0){
    tested <- which(vapply(cells, function(x) is.null(x$inLayer), TRUE));
    fdr <- p.adjust(vapply(cells[tested], function(x) x$p, 0), "BH");
    for(k in seq_along(tested)) cells[[tested[k]]]$fdr <- signif(fdr[k], 3);
  }
  factors <- lapply(names(facs), function(f) list(name = f, kind = facs[[f]],
                    levels = if(facs[[f]] == "group") length(setdiff(unique(na.omit(as.character(meta[[f]]))), c("", "NA"))) else NULL));
  res <- list(layers = out.layers, factors = factors, cells = cells, covariates = as.list(covs), perm = perm, person = person.col,
              skipped = as.list(setdiff(colnames(meta), c(names(facs), covs))),
              seconds = round(proc.time()[["elapsed"]] - t0, 2));
  return(as.character(jsonlite::toJSON(res, auto_unbox = TRUE, null = "null", na = "null", digits = I(4))));
}

# The columns to test: a category with 2 to 12 levels and at least 2 samples in two levels, or a
# number with more than 6 values. Sample IDs and constant columns are skipped.
.var.factors <- function(meta, covs){
  out <- list();
  for(f in setdiff(colnames(meta), covs)){
    v <- meta[[f]]; ok <- !is.na(v) & as.character(v) != "" & as.character(v) != "NA";
    u <- unique(as.character(v[ok]));
    num <- suppressWarnings(as.numeric(as.character(v[ok])));
    if(length(u) < 2) next;
    if(all(!is.na(num)) && length(u) > 6){ out[[f]] <- "number"; next; }
    tb <- table(as.character(v[ok]));
    if(length(u) <= 12 && sum(tb >= 2) >= 2) out[[f]] <- "group";
  }
  return(out);
}

.var.label <- function(ds){
  if((isTRUE(ds$platform) || .is.clin(ds$type) || grepl("[0-9]$|^met_u", ds$type)) && !is.null(ds$readableType)) return(ds$readableType);   # "Metabolomics (GC-MS)", "Clinical labs", "Proteomics 2"
  t <- if(is.null(ds$type)) "" else as.character(ds$type);
  lab <- c(rna_b = "Transcriptomics", prot = "Proteomics", met_t = "Metabolomics", met_u = "Metabolomics",
           mirna = "miRNA", mic_m = "Microbiome", clin = "Clinical/phenotype", cpg = "Methylation", lipid = "Lipidomics");
  t <- sub("^(met_[tu])[0-9]+$", "\\1", t);   # further metabolomics platforms
  return(if(t %in% names(lab)) unname(lab[t]) else t);
}

# Bray-Curtis on arcsine-square-root relative abundance (the microbiome convention), from the data
# before normalization, when the layer is a microbiome table (auto) or Bray-Curtis is asked for and
# the values are not negative; Euclidean on the processed data otherwise.
.var.distance <- function(ds, rdtSet, dist.opt){
  x <- .block.weighted(.layer.data(ds, rdtSet), ds);   # merged platforms: each platform weighted as a block
  x <- x[, colSums(!is.na(x)) > 0, drop = FALSE];
  want.bray <- dist.opt == "bray" || (dist.opt == "auto" && grepl("^mic", as.character(ds$type)));
  if(want.bray && !is.null(ds$data.annotated.path) && file.exists(ds$data.annotated.path)){
    raw <- tryCatch(qs::qread(ds$data.annotated.path), error = function(e) NULL);
    if(!is.null(raw)){
      raw <- as.matrix(raw[intersect(rownames(x), rownames(raw)), intersect(colnames(x), colnames(raw)), drop = FALSE]);
      raw[is.na(raw)] <- 0;
      if(nrow(raw) > 1 && all(raw >= 0) && all(colSums(raw) > 0)){
        ra <- sweep(raw, 2, colSums(raw), "/");
        d <- vegan::vegdist(t(asin(sqrt(ra))), method = "bray");
        return(list(d = d, name = "Bray-Curtis", features = nrow(raw)));
      }
    }
  }
  x[is.na(x)] <- 0;
  return(list(d = dist(t(x)), name = "Euclidean", features = nrow(x)));
}

# R2 and p of one factor after the covariates (adonis2, by = "terms", the factor last). person: the individual of each of
# smpl (.person.of), or NULL; with repeated individuals the p comes from .var.perm.p instead of free permutations.
.var.permanova <- function(d, meta, smpl, f, kind, covs, perm, person = NULL){
  m <- meta[smpl, c(covs, f), drop = FALSE];
  for(c in colnames(m)){
    v <- as.character(m[[c]]); v[v %in% c("", "NA")] <- NA;
    num <- suppressWarnings(as.numeric(v));
    m[[c]] <- if((c == f && kind == "number") || (c != f && all(!is.na(num[!is.na(v)])) && length(unique(na.omit(v))) > 6)) num else factor(v);
  }
  keep <- complete.cases(m);
  if(kind == "group") keep <- keep & m[[f]] %in% names(which(table(m[[f]][keep]) >= 2));
  if(sum(keep) < 6) return(NULL);
  m <- droplevels(m[keep, , drop = FALSE]);
  if(kind == "group" && nlevels(m[[f]]) < 2) return(NULL);
  dm <- as.matrix(d)[smpl[keep], smpl[keep]];
  pk <- if(is.null(person)) NULL else person[keep];
  restrict <- !is.null(pk) && anyDuplicated(pk) > 0;
  fit <- vegan::adonis2(as.dist(dm) ~ ., data = m, permutations = if(restrict) 0 else perm, by = "terms");
  row <- which(rownames(fit) == f);
  if(length(row) == 0) row <- nrow(fit) - 2;   # the last term before Residual and Total
  out <- list(r2 = signif(fit$R2[row], 4), p = signif(fit$`Pr(>F)`[row], 3), f = signif(fit$F[row], 4), n = sum(keep));
  if(restrict){
    pp <- .var.perm.p(dm, m, f, pk, perm);
    if(is.na(pp$p)) return(NULL);   # a column constant within individuals, after adjusting for the individual
    out$p <- signif(pp$p, 3); out$shuffle <- pp$shuffle;
  }
  return(out);
}

# PERMANOVA p with several samples per individual (Anderson 2001; restricted permutations as in Winkler et al. 2015,
# NeuroImage 123:253). A column that stays the same within every individual (diet, sex) is shuffled between individuals,
# each keeping all its samples ("individuals"); any other column (age, time point) within each individual ("within").
# Free permutations would count an individual's samples as independent. vegan's permute needs equal numbers of samples per
# individual to move whole individuals, so the shuffles are drawn here and the pseudo-F is computed from the Gower-centred
# distances (the same F as adonis2, the factor after the covariates). With covariates, the column is permuted as is (as
# adonis2 does), which is exact only when it is unrelated to them.
.var.perm.p <- function(dm, m, f, person, perm){
  n <- nrow(dm);
  A <- -0.5 * dm^2;
  G <- A - outer(rowMeans(A), colMeans(A), "+") + mean(A);
  trG <- sum(diag(G));
  cv <- setdiff(colnames(m), f);
  X0 <- if(length(cv)) stats::model.matrix(~ ., m[, cv, drop = FALSE]) else matrix(1, n, 1);
  q0 <- qr(X0); Q0 <- qr.Q(q0)[, seq_len(q0$rank), drop = FALSE];
  t0 <- sum(Q0 * (G %*% Q0));
  Fof <- function(v){   # the column's part the covariates do not explain, so the covariates are fitted once
    Xf <- stats::model.matrix(~ v)[, -1, drop = FALSE];
    R <- Xf - Q0 %*% crossprod(Q0, Xf);
    R <- R[, sqrt(colSums(R^2)) > 1e-7 * sqrt(colSums(Xf^2)), drop = FALSE];
    if(!ncol(R)) return(NaN);
    q <- qr(R); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE];
    dt <- sum(Q * (G %*% Q));
    (dt / q$rank) / ((trG - t0 - dt) / (n - q0$rank - q$rank));
  }
  v <- m[[f]];
  between <- all(tapply(as.character(v), person, function(x) length(unique(x)) == 1));
  ids <- unique(person); first <- match(ids, person); who <- match(person, ids);
  blocks <- split(seq_len(n), person);
  F0 <- Fof(v);
  if(!is.finite(F0)) return(list(p = NA));
  Fp <- vapply(seq_len(perm), function(i){
    if(between) idx <- first[sample.int(length(ids))][who]   # each individual takes another's value
    else { idx <- seq_len(n); for(b in blocks) idx[b] <- b[sample.int(length(b))]; }
    Fof(v[idx]);
  }, 0);
  return(list(p = (sum(Fp >= F0 - 1e-8 * abs(F0)) + 1) / (perm + 1), f = F0, shuffle = if(between) "individuals" else "within"));
}

# ---------------------------------------------------------------- metadata links
# "How do the metadata columns relate?": one column (a number, e.g. a diet-quality score) against
# every other metadata column, adjusted for chosen covariates. Numbers: partial Spearman
# correlation (ranks, both residualized on the covariates). Groups: Kruskal-Wallis of the
# residualized ranks of the target, with epsilon-squared as the effect. BH FDR over all columns.
GetSheetLinks <- function(target, covs = character(0)){
  meta <- .meta.all(.get.rdt.set());
  if(!(target %in% colnames(meta))) return(.var.json(list(error = paste0("The column ", target, " is not in the metadata."))));
  covs <- setdiff(intersect(covs, colnames(meta)), target);
  facs <- .var.factors(meta, c(covs, target));
  y <- suppressWarnings(as.numeric(as.character(meta[[target]])));
  if(sum(!is.na(y)) < 6) return(.var.json(list(error = paste0(target, " is not a column of numbers."))));
  C <- if(length(covs)) .var.cov.frame(meta, covs) else NULL;
  rows <- list();
  for(f in names(facs)){
    v <- meta[[f]];
    x <- if(facs[[f]] == "number") suppressWarnings(as.numeric(as.character(v))) else { u <- as.character(v); u[u %in% c("", "NA")] <- NA; factor(u) };
    ok <- !is.na(y) & !is.na(x);
    if(!is.null(C)) ok <- ok & stats::complete.cases(C);
    if(sum(ok) < 6) next;
    ry <- .var.resid(rank(y[ok]), if(is.null(C)) NULL else C[ok, , drop = FALSE]);
    if(facs[[f]] == "number"){
      rx <- .var.resid(rank(x[ok]), if(is.null(C)) NULL else C[ok, , drop = FALSE]);
      r <- suppressWarnings(stats::cor(rx, ry));
      k <- if(is.null(C)) 0 else ncol(stats::model.matrix(~ ., C[ok, , drop = FALSE])) - 1;
      df <- sum(ok) - 2 - k;
      if(!is.finite(r) || df < 1) next;
      p <- 2 * stats::pt(-abs(r * sqrt(df / max(1e-12, 1 - r^2))), df);
      rows[[length(rows) + 1]] <- list(name = f, kind = "number", effect = round(r, 3), p = signif(p, 3), n = sum(ok));
    }else{
      g <- droplevels(x[ok]);
      if(nlevels(g) < 2 || any(table(g) < 2)) next;
      kw <- stats::kruskal.test(ry, g);
      eps <- unname(kw$statistic) / (sum(ok) - 1);
      med <- tapply(y[ok], g, stats::median);
      rows[[length(rows) + 1]] <- list(name = f, kind = "group", effect = round(eps, 3), p = signif(kw$p.value, 3), n = sum(ok),
                                       levels = as.list(names(med)), medians = as.list(signif(unname(med), 4)));
    }
  }
  if(length(rows)){
    fdr <- p.adjust(vapply(rows, function(x) x$p, 0), "BH");
    for(i in seq_along(rows)) rows[[i]]$fdr <- signif(fdr[i], 3);
  }
  return(.var.json(list(target = target, covariates = as.list(covs), rows = rows)));
}

.var.json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = I(4)));

.var.cov.frame <- function(meta, covs){
  C <- meta[, covs, drop = FALSE];
  for(c in covs){
    v <- as.character(C[[c]]); v[v %in% c("", "NA")] <- NA;
    num <- suppressWarnings(as.numeric(v));
    C[[c]] <- if(all(!is.na(num[!is.na(v)])) && length(unique(na.omit(v))) > 6) num else factor(v);
  }
  return(C);
}

.var.resid <- function(v, C){
  if(is.null(C) || ncol(C) == 0) return(v - mean(v));
  C <- droplevels(C);
  for(c in colnames(C)) if(is.numeric(C[[c]])) C[[c]] <- rank(C[[c]]);   # Spearman: covariates as ranks too
  keep <- vapply(C, function(z) if(is.factor(z)) nlevels(z) > 1 else stats::var(z) > 0, TRUE);
  if(!any(keep)) return(v - mean(v));
  return(stats::resid(stats::lm(v ~ ., data = C[, keep, drop = FALSE])));
}
