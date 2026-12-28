##################################################
## R scripts for OmicsAnalyst
## Description: regulator activity (Secure/RegulatorView.xhtml, the "Regulators" step of the
##   Analysis Overview). Transcription factors and miRNAs are rarely measured, but their targets
##   are: the activity of each regulator in each sample is scored from its known targets in a gene
##   or protein table, then compared between groups or linked to a trait. It adds the regulatory
##   layer to a single table; it is inferred from that table, so it is not independent evidence.
##
##   Score: decoupleR's univariate linear model (run_ulm): in each sample, the genes (z-scored across
##   samples) regressed on the regulator's signed target weights (0 for other genes); the t-value
##   is the activity. Networks come from the knowledge graph (kg_<org>.sqlite, util_kg.R): CollecTRI for
##   TFs (tf2gene's <org>_collectri, made offline by rscripts/make_collectri_tables.R), else the older
##   OmniPath (human) or TRRUST tables. miRNA -> targets confirmed by reporter assay, Western blot or
##   qPCR (miRTarBase), weight -1.
###################################################

# layer: dataset name ("" = the first transcriptomics, else proteomics layer); var: metadata column
# (groups or a number); covs: columns to adjust for; person: person column or "NA"; kind: both | tf
# | mir; min.targets: measured targets a regulator needs. Writes regulator_activity.csv (all
# regulators x samples). Returns JSON for the page.
GetRegulatorActivity <- function(layer = "", var = "", covs = character(0), person = "NA", kind = "both", min.targets = 10){
  if(!CheckRPackages("decoupleR", "Scoring the regulators")) return(.reg.json(list(error = msg.vec[1])));   # the page shows it
  t0 <- proc.time()[["elapsed"]];
  rdtSet <- .get.rdt.set();
  meta <- .meta.all(rdtSet);
  if(!nzchar(layer)) layer <- .reg.layer();
  if(is.null(layer) || !nzchar(layer)) return(.reg.json(list(error = "There is no gene or protein table to score regulators from.")));
  ds <- readDataset(layer);
  x <- .layer.data(ds, rdtSet);
  x <- x[rowSums(!is.na(x)) >= max(3, 0.8 * ncol(x)), , drop = FALSE];
  x <- t(apply(x, 1, function(r){ r[is.na(r)] <- mean(r, na.rm = TRUE); r }));
  z <- t(scale(t(x)));
  z <- z[apply(z, 1, function(r) all(is.finite(r))), , drop = FALSE];
  if(nrow(z) < 50) return(.reg.json(list(error = "Too few features with values in every sample.")));

  org <- omicsnet.org();
  nets <- list();
  if(kind %in% c("both", "tf")) nets$tf <- .reg.tf.net(org);
  if(kind %in% c("both", "mir")) nets$mir <- .reg.mir.net(org);
  nets <- nets[vapply(nets, function(n) !is.null(n) && nrow(n) > 0, TRUE)];
  if(length(nets) == 0) return(.reg.json(list(error = paste0("No regulator database for this organism (", org, ")."))));

  A <- NULL; info <- NULL; W.all <- list();
  for(k in names(nets)){
    net <- nets[[k]];
    net <- net[net$entrez %in% rownames(z), , drop = FALSE];
    cnt <- table(net$reg);
    keep <- names(cnt)[cnt >= min.targets];
    if(length(keep) == 0) next;
    net <- net[net$reg %in% keep, , drop = FALSE];
    a <- .reg.ulm(z, data.frame(source = paste0(k, ":", net$reg), target = net$entrez, mor = net$w), min.targets);
    a <- a[paste0(k, ":", keep), , drop = FALSE];
    A <- rbind(A, a);
    W.all[[k]] <- Matrix::sparseMatrix(i = match(net$entrez, rownames(z)), j = match(net$reg, keep), x = net$w,
                                       dims = c(nrow(z), length(keep)), dimnames = list(rownames(z), paste0(k, ":", keep)));
    lab <- net[!duplicated(net$reg), c("reg", "label", "self")];
    lab <- lab[match(keep, lab$reg), ];
    info <- rbind(info, data.frame(id = paste0(k, ":", keep), name = lab$label, kind = k, self = lab$self,
                                   n = as.integer(cnt[keep]), stringsAsFactors = FALSE));
  }
  if(is.null(A)) return(.reg.json(list(error = paste0("No regulator has ", min.targets, " or more measured targets in this table."))));
  out.file <- "regulator_activity.csv";
  utils::write.csv(data.frame(regulator = info$name, type = toupper(info$kind), targets = info$n, A, check.names = FALSE),
                   out.file, row.names = FALSE);

  fit <- .reg.fit(A, meta, var, covs, person);
  if(!is.null(fit$error)) return(.reg.json(c(fit, list(layer = layer))));
  info$stat <- signif(fit$stat, 4); info$p <- signif(fit$p, 3); info$fdr <- signif(p.adjust(fit$p, "BH"), 3);
  zu <- fit$prep(z);
  info$pRandom <- .reg.null.p(z, fit, info$n, min.targets);
  # passes on its own (FDR over the regulators) and beats random gene sets of its size (p < 0.05, a filter against broad
  # shifts; BH on it as well, over hundreds of regulators, left none of 733 on the one-table example: too strict)
  info$specific <- info$fdr < 0.05 & info$pRandom < 0.05;
  ord <- order(!info$specific, info$p);

  # what moves each regulator: its targets whose signed change agrees most
  fam <- .reg.families(info$name, info$kind);
  ge <- .reg.gene.effect(zu, fit);
  Au <- fit$prep(A);
  regs <- lapply(seq_len(nrow(info)), function(i){
    r <- list(id = info$id[i], name = info$name[i], kind = info$kind[i], n = info$n[i], stat = info$stat[i], p = info$p[i], fdr = info$fdr[i],
              pRandom = signif(info$pRandom[i], 3), specific = info$specific[i], family = fam[i]);
    if(fit$trait){ r$rho <- round(fit$rho[i], 3); } else { r$means <- as.list(unname(round(fit$means[i, ], 3))); }
    {
      W <- W.all[[info$kind[i]]]; w <- W[, info$id[i]]; w <- w[w != 0];
      dirn <- if(fit$trait) sign(fit$rho[i]) else 1;   # groups: effects are already highest minus lowest group
      eff <- ge$eff(fit, i, names(w));
      ce <- w * eff * ifelse(dirn == 0, 1, dirn);
      ce <- sort(ce, decreasing = TRUE);
      # the page's regulator map: outlines regulators sharing most targets; a click lists them by contribution, with
      # their change, what the regulator does to them (CollecTRI sign; a miRNA lowers) and how many go against it
      if(info$specific[i]){
        r$targets <- I(names(ce)); r$tlab <- I(.reg.symbol(ds, names(ce)));
        r$tup <- I(as.integer(eff[names(ce)] > 0)); r$tmor <- I(as.integer(sign(w[names(ce)]))); r$nWith <- sum(ce > 0);
      }
      g <- head(names(ce), 6);
      r$drivers <- lapply(g, function(e) list(id = e, name = .reg.symbol(ds, e), up = unname(ge$eff(fit, i, e) > 0), sign = unname(w[e])));
      if(!is.na(info$self[i]) && info$self[i] %in% rownames(zu)){
        se <- ge$eff(fit, i, info$self[i]);
        r$selfEffect <- round(unname(se), 3);
      }
    }
    r;
  });
  regs <- regs[ord];
  hm <- head(ord, 30);
  so <- fit$order;
  reg.last <<- list(A = Au, samples = fit$samples, groupOf = fit$groupOf, trait = fit$trait, names = setNames(info$name, info$id),
                    var = var, tfSource = attr(nets$tf, "source"),   # recorded for the analysis summary
                    tested = list(tf = sum(info$kind == "tf"), mir = sum(info$kind == "mir")),
                    sig = list(tf = sum(info$kind == "tf" & info$fdr < 0.05), mir = sum(info$kind == "mir" & info$fdr < 0.05)));
  res <- list(layer = layer, layerLabel = .var.label(ds), org = org, tfSource = attr(nets$tf, "source"),
              tfFromDb = identical(attr(nets$tf, "source"), "CollecTRI"),
              sqlitePath = if(exists("sqlite.path") && !is.null(sqlite.path)) sqlite.path else "",
              var = var, trait = fit$trait, levels = fit$levels, covariates = as.list(fit$covs),
              model = fit$model, units = fit$units, kinds = as.list(names(nets)), minTargets = min.targets,
              tested = list(tf = sum(info$kind == "tf"), mir = sum(info$kind == "mir")),
              sig = list(tf = sum(info$kind == "tf" & info$fdr < 0.05), mir = sum(info$kind == "mir" & info$fdr < 0.05)),
              specific = list(tf = sum(info$kind == "tf" & info$specific), mir = sum(info$kind == "mir" & info$specific)),
              regulators = regs,
              heat = list(ids = info$id[hm], names = info$name[hm], samples = fit$samples[so], group = fit$groupOf[so],
                          z = lapply(hm, function(i) round(as.numeric(Au[i, fit$samples[so]]), 3))),
              file = out.file, seconds = round(proc.time()[["elapsed"]] - t0, 2));
  return(.reg.json(res));
}

# DNA-binding family of each TF (Lambert et al. 2018, Cell 172:650, "The Human Transcription Factors": resources/data/
# tf_families.csv, symbol and family of the 1,639 TFs); mouse symbols by their human form; the miRNAs as one group
.reg.families <- function(name, kind){
  tab <- tryCatch(utils::read.csv(.oa.lib.file("tf_families.csv"), stringsAsFactors = FALSE), error = function(e) NULL);
  f <- if(is.null(tab)) rep(NA_character_, length(name)) else tab$family[match(toupper(name), toupper(tab$symbol))];
  f[is.na(f) | f == "Unknown"] <- "Other or unknown family";
  f[kind == "mir"] <- "miRNAs";
  f;
}

# the activity of one regulator in each sample, with the sample's group or trait value (detail plot)
GetRegulatorSamples <- function(id){
  if(!exists("reg.last") || !(id %in% rownames(reg.last$A))) return(.reg.json(list(error = "Run the analysis first.")));
  return(.reg.json(list(id = id, name = unname(reg.last$names[id]), samples = reg.last$samples, value = round(as.numeric(reg.last$A[id, ]), 3),
                        group = reg.last$groupOf, trait = reg.last$trait)));
}

.reg.json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = I(4)));

.reg.layer <- function(){
  for(pre in c("^rna", "^prot")){
    for(n in names(mdata.all)){
      ds <- tryCatch(readDataset(n), error = function(e) NULL);
      if(!is.null(ds) && grepl(pre, as.character(ds$type))) return(n);
    }
  }
  return(NULL);
}

.reg.symbol <- function(ds, e){
  lab <- .plan.labels(ds, e);
  todo <- lab == e;   # no label in the table: the gene database's symbol
  if(any(todo) && exists("omicsnet.entrez2symbol")){
    s <- tryCatch(omicsnet.entrez2symbol(e[todo]), error = function(err) character(0));
    k <- unname(s[e[todo]]); ok <- !is.na(k) & nzchar(k);
    lab[todo][ok] <- k[ok];
  }
  return(unname(lab));
}

# TF -> target edges: reg (TF id: symbol in CollecTRI), label (TF symbol), self (TF Entrez, to look up its own
# expression), entrez (target), w (+1/-1). Cached per organism for the session.
.reg.tf.net <- function(org){
  key <- paste0("tf.", org);
  if(exists("reg.net.cache") && !is.null(reg.net.cache[[key]])) return(reg.net.cache[[key]]);
  srcs <- .kgdb.sources(org)$source;   # the knowledge graph (kg_<org>.sqlite, util_kg.R)
  net <- NULL; src <- "CollecTRI";
  if("collectri" %in% srcs){   # tf2gene's <org>_collectri (rscripts/make_collectri_tables.R)
    d <- .kgdb.edges(org, "collectri");
    net <- data.frame(reg = d$sname, label = d$sname, self = d$sid, entrez = d$did, w = d$sign, stringsAsFactors = FALSE);
  }else if(org == "hsa" && "omnipath" %in% srcs){   # older tables; sign -1: inhibition only
    d <- .kgdb.edges(org, "omnipath");
    net <- data.frame(reg = d$sid, label = d$sname, self = d$sid, entrez = d$did, w = ifelse(d$sign == -1, -1, 1), stringsAsFactors = FALSE);
    src <- "OmniPath (older table; CollecTRI is not in this server's knowledge graph, kg_<org>.sqlite)";
  }else if("trrust" %in% srcs){
    d <- .kgdb.edges(org, "trrust");
    net <- data.frame(reg = d$sid, label = d$sname, self = d$sid, entrez = d$did, w = ifelse(d$sign == -1, -1, 1), stringsAsFactors = FALSE);   # sign -1: Repression
    src <- "TRRUST (CollecTRI is not in this server's knowledge graph, kg_<org>.sqlite)";
  }
  if(!is.null(net)){
    net <- net[!is.na(net$entrez) & nzchar(net$entrez) & !is.na(net$reg), , drop = FALSE];
    net$entrez <- as.character(net$entrez); net$reg <- as.character(net$reg); net$self <- as.character(net$self);
    net <- net[!duplicated(paste(net$reg, net$entrez)), , drop = FALSE];
    attr(net, "source") <- src;
  }
  .reg.cache(key, net);
  return(net);
}

# miRNA -> target edges confirmed by reporter assay, Western blot or qPCR; w = -1 (repression)
.reg.mir.net <- function(org){
  key <- paste0("mir.", org);
  if(exists("reg.net.cache") && !is.null(reg.net.cache[[key]])) return(reg.net.cache[[key]]);
  net <- NULL;
  if("mir2gene" %in% .kgdb.sources(org)$source){   # evidence: mir2gene's experiment
    d <- .kgdb.edges(org, "mir2gene", where = paste("lower(e.evidence) LIKE '%luciferase%' OR lower(e.evidence) LIKE '%reporter%' OR lower(e.evidence) LIKE '%western%'",
                                                    "OR lower(e.evidence) LIKE '%qrt-pcr%' OR lower(e.evidence) LIKE '%immunoblot%' OR lower(e.evidence) LIKE '%elisa%'"));
    d <- d[!is.na(d$did) & nzchar(d$did), , drop = FALSE];
    net <- data.frame(reg = d$sname, label = d$sname, self = NA_character_, entrez = as.character(d$did), w = -1, stringsAsFactors = FALSE);
    net <- net[!duplicated(paste(net$reg, net$entrez)), , drop = FALSE];
  }
  .reg.cache(key, net);
  return(net);
}

.reg.cache <- function(key, val){
  if(!exists("reg.net.cache")) reg.net.cache <<- list();
  reg.net.cache[[key]] <<- if(is.null(val)) data.frame() else val;
}

# limma on the activity matrix: groups (F-test over the levels) or a number (slope); covariates as
# extra terms; a person column as in the plan (each person as their own control when the column
# changes within people, else the samples of a person averaged).
.reg.fit <- function(A, meta, var, covs, person){
  if(!(var %in% colnames(meta))) return(list(error = paste0("The column ", var, " is not in the metadata.")));
  s <- intersect(colnames(A), rownames(meta));
  md <- meta[s, , drop = FALSE]; m <- A[, s, drop = FALSE];
  raw <- as.character(md[[var]]); raw[raw %in% c("", "NA")] <- NA;
  num <- suppressWarnings(as.numeric(raw));
  trait <- all(!is.na(num[!is.na(raw)])) && length(unique(na.omit(raw))) > 6;
  covs <- setdiff(intersect(covs, colnames(md)), c(var, person));
  C <- if(length(covs)) .var.cov.frame(md, covs) else NULL;
  keep <- !is.na(raw) & (if(is.null(C)) TRUE else stats::complete.cases(C));
  pers <- if(!is.null(person) && person != "NA" && person %in% colnames(md)) as.character(md[[person]]) else NULL;
  y <- if(trait) num[keep] else raw[keep];
  m <- m[, keep, drop = FALSE]; if(!is.null(C)) C <- droplevels(C[keep, , drop = FALSE]); if(!is.null(pers)) pers <- pers[keep];
  if(!trait){
    tb <- table(y); lv <- names(tb)[tb >= 2];
    k2 <- y %in% lv; m <- m[, k2, drop = FALSE]; y <- y[k2]; if(!is.null(C)) C <- droplevels(C[k2, , drop = FALSE]); if(!is.null(pers)) pers <- pers[k2];
    if(length(lv) < 2) return(list(error = paste0(var, " needs two groups with at least 2 samples each.")));
  }
  within <- !is.null(pers) && mean(tapply(y, pers, function(z) length(unique(z)) > 1)) >= 0.5;
  model <- "samples"; grp <- NULL; sel <- colnames(m);
  if(!is.null(pers) && !within){
    grp <- split(seq_len(ncol(m)), pers);
    m <- .reg.avg(m, grp);
    y <- vapply(grp, function(ix) y[ix[1]], if(trait) 0 else "");
    if(!is.null(C)) C <- droplevels(C[vapply(grp, function(ix) ix[1], 0L), , drop = FALSE]);
    model <- "people";
  }else if(within){ model <- "within"; }
  if(ncol(m) < 4) return(list(error = "Too few samples."));
  x <- if(trait) as.numeric(scale(y)) else factor(y);
  df <- data.frame(.reg.x = x);
  if(!is.null(C)) df <- cbind(C, df);
  if(within) df <- cbind(df, pers. = factor(pers));
  X <- stats::model.matrix(~ ., data = df);
  X <- X[, colSums(abs(X)) > 0, drop = FALSE];
  q <- qr(X); X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE];
  xc <- grep("^\\.reg\\.x", colnames(X));
  if(length(xc) == 0) return(list(error = paste0(var, " cannot be separated from the covariates.")));
  # prep: any features x samples matrix (activities, genes, random sets) to the units analysed
  prep <- function(M){ M <- M[, sel, drop = FALSE]; if(!is.null(grp)) M <- .reg.avg(M, grp); M };
  statOf <- function(M){
    f <- limma::eBayes(limma::lmFit(M, X));
    if(length(xc) == 1) return(list(stat = f$t[, xc], p = f$p.value[, xc]));
    tt <- limma::topTable(f, coef = colnames(X)[xc], number = Inf, sort.by = "none");
    list(stat = tt$F, p = tt$P.Value);
  };
  st <- statOf(m);
  out <- list(trait = trait, stat = st$stat, p = st$p, covs = covs, model = model, units = if(within) length(unique(pers)) else ncol(m),
              samples = colnames(m), y = y, prep = prep, statOf = statOf, X = X);
  if(trait){
    out$rho <- apply(m, 1, function(a) suppressWarnings(stats::cor(a, y, method = "spearman")));
    out$levels <- list(); out$order <- order(y); out$groupOf <- signif(y, 4);
  }else{
    lv <- levels(factor(y));
    out$levels <- as.list(lv);
    out$means <- vapply(lv, function(l) rowMeans(m[, y == l, drop = FALSE]), numeric(nrow(m)));
    if(is.null(dim(out$means))) out$means <- matrix(out$means, nrow = nrow(m), dimnames = list(rownames(m), lv));
    out$hi <- lv[apply(out$means, 1, which.max)]; out$lo <- lv[apply(out$means, 1, which.min)];
    out$order <- order(factor(y, levels = lv)); out$groupOf <- y;
  }
  return(out);
}

# per-gene effect matching a regulator's contrast: for groups, mean z in its highest-activity group
# minus its lowest (sign: positive when the gene follows the regulator up); for a number, Spearman rho
.reg.avg <- function(M, grp){
  out <- vapply(grp, function(ix) rowMeans(M[, ix, drop = FALSE]), numeric(nrow(M)));
  if(is.null(dim(out))) out <- matrix(out, nrow = nrow(M));
  rownames(out) <- rownames(M); colnames(out) <- names(grp);
  return(out);
}

# Competitive p: is the regulator's target set more changed than random sets of measured genes of
# the same size? Strong group effects shift most gene sets, so the plain test alone calls nearly
# every regulator. Random sets per size band (weights +1), scored with the same run_ulm on the same
# genes and tested with the same model. Each test's p as a z-score (signed for one coefficient); the
# random sets' z-scores give the null, a normal fitted by median and MAD (Efron's empirical null),
# which takes the shift and spread that broad group effects and inter-gene correlation give every set.
# Counting random sets instead, p = (1 + #null >= obs)/(R + 1), cannot go below 1/(R + 1).
.reg.null.p <- function(z, fit, sizes, minsize, R = 2000){
  set.seed(1);
  bands <- cut(sizes, c(0, 12, 16, 22, 30, 45, 70, 110, 180, 300, Inf), right = FALSE);
  lv <- levels(droplevels(bands));
  nn <- vapply(lv, function(b) min(nrow(z), max(minsize, round(stats::median(sizes[bands == b])))), 0);
  ix <- unlist(lapply(seq_along(lv), function(k) unlist(lapply(seq_len(R), function(j) sample.int(nrow(z), nn[k])))));
  src <- rep(paste0("rand", rep(seq_along(lv), each = R), "_", seq_len(R)), rep(nn, each = R));
  W <- Matrix::sparseMatrix(i = ix, j = match(src, unique(src)), x = 1, dims = c(nrow(z), length(unique(src))),
                            dimnames = list(rownames(z), unique(src)));
  S <- fit$prep(.reg.ulm.fast(z, W));
  signed <- length(grep("^\\.reg\\.x", colnames(fit$X))) == 1;   # one coefficient: t (two-sided); else F (upper tail)
  zOf <- function(st, pv){ pv <- pmax(pv, 1e-300); if(signed) sign(st) * stats::qnorm(pv / 2, lower.tail = FALSE) else stats::qnorm(pv, lower.tail = FALSE) };
  zo <- zOf(fit$stat, fit$p);
  p <- rep(NA_real_, length(sizes));
  for(k in seq_along(lv)){
    ix <- which(bands == lv[k]);
    nul <- fit$statOf(S[grep(paste0("^rand", k, "_"), rownames(S)), , drop = FALSE]);
    zn <- zOf(nul$stat, nul$p); d <- stats::median(zn, na.rm = TRUE); s <- max(stats::mad(zn, na.rm = TRUE), 1e-6);
    p[ix] <- if(signed) 2 * stats::pnorm(-abs(zo[ix] - d) / s) else stats::pnorm((zo[ix] - d) / s, lower.tail = FALSE);
  }
  return(p);
}

# The same univariate linear model in closed form, for the many random sets (run_ulm reshapes a long
# network table first, which takes most of the time): per sample, the t-value of the slope of the
# genes on the weights = r sqrt((n - 2) / (1 - r^2)), r = correlation over all n genes (weight 0 off
# the set). Checked against run_ulm. W: genes x sets (sparse).
.reg.ulm.fast <- function(z, W){
  n <- nrow(z);
  sw <- Matrix::colSums(W); sww <- Matrix::colSums(W^2);
  sy <- colSums(z); syy <- colSums(z^2);
  sxy <- as.matrix(Matrix::crossprod(W, z));                      # sets x samples
  cov <- sxy - outer(sw, sy) / n;
  vx <- sww - sw^2 / n; vy <- syy - sy^2 / n;
  r <- cov / sqrt(outer(vx, vy));
  t <- r * sqrt((n - 2) / pmax(1e-12, 1 - r^2));
  dimnames(t) <- list(colnames(W), colnames(z));
  return(t);
}

# decoupleR's univariate linear model: sources x samples matrix of t-values. Runs in this R process
# (no parallel back end, no network access).
.reg.ulm <- function(z, net, minsize){
  r <- decoupleR::run_ulm(mat = z, network = net, .source = "source", .target = "target", .mor = "mor", minsize = minsize);
  src <- unique(r$source); smp <- colnames(z);
  m <- matrix(NA_real_, length(src), length(smp), dimnames = list(src, smp));
  m[cbind(match(r$source, src), match(r$condition, smp))] <- r$score;
  return(m);
}

.reg.gene.effect <- function(z, fit){
  list(eff = function(fit, i, genes){
    genes <- intersect(genes, rownames(z));
    zz <- z[genes, , drop = FALSE];
    if(fit$trait){
      r <- apply(zz, 1, function(g) suppressWarnings(stats::cor(g, fit$y, method = "spearman")));
    }else{
      hi <- fit$hi[i]; lo <- fit$lo[i];
      r <- rowMeans(zz[, fit$y == hi, drop = FALSE]) - rowMeans(zz[, fit$y == lo, drop = FALSE]);
    }
    r[is.na(r)] <- 0;
    setNames(as.numeric(r), genes);
  });
}
