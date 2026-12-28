##################################################
## R scripts for OmicsAnalyst
## Description: Several tables of one kind on the same samples (the Platform check, required before Harmonization, from the
##   upload page: metabolomics platforms such as NMR, GC-MS, LC-MS, Raman; two proteomics assays; two gene panels ...). Platform check (each platform cleaned on its own, samples,
##   shared compounds (by ID, else by name) and their agreement, redundancy, block weighting, the samples on each platform), then either
##   one merged table (low-level fusion, block weights applied by .int.data) or the platforms as
##   separate layers for the vertical methods.
##
## State lives in its own file per kind (.plat.file, set by the caller: PlatformBean), built from the layers (PlatFromLayers):
##   platforms  named list; each: name, file (its layer), type (the layer's), kind (compound | spectral | peaks | feature:
##              another kind, matched by its mapped IDs, key), idType
##              (name | hmdb | kegg | pubchem | chebi | NA), data (features x samples matrix,
##              row names = uploaded feature names, made unique), dup (number of renamed duplicates)
##   check      last PlatCheck() result (match table, agreement, regions, weights, each platform's cleaned values)
##
## Sourced on demand (RDataUtils), not part of the compiled LoadScripts set.
###################################################

.plat.file <- "plat.set.qs"
.plat.get <- function() if (file.exists(.plat.file)) qs::qread(.plat.file) else list(platforms = list(), check = NULL)
.plat.put <- function(ps) { qs::qsave(ps, .plat.file); invisible(1L) }
.plat.msg <- function(msg) { msg.vec <<- msg; invisible(0L) }

PlatReset <- function() { if (file.exists(.plat.file)) file.remove(.plat.file); invisible(1L) }

# ---------------------------------------------------------------- platforms
# Data table: first column = feature names or IDs, header = sample names (as for the other uploads).
# Returns 1, or 0 with the reason in msg.vec.
PlatAdd <- function(path, name = "", kind = "compound", idType = "name") {
  suppressMessages(library(data.table))
  d <- tryCatch(fread(path, header = TRUE, data.table = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(d) || ncol(d) < 3) return(.plat.msg("Could not read the table: it needs a first column of feature names and one column per sample (comma separated)."))
  ids <- trimws(as.character(d[[1]])); X <- d[, -1, drop = FALSE]
  keep <- !is.na(ids) & nzchar(ids) & !grepl("^#", ids)
  ids <- ids[keep]; X <- X[keep, , drop = FALSE]
  X <- suppressWarnings(apply(as.matrix(X), 2, as.numeric))
  if (is.null(dim(X))) X <- matrix(X, nrow = length(ids))
  if (all(is.na(X))) return(.plat.msg("The table has no numeric values."))
  colnames(X) <- trimws(colnames(d)[-1])
  if (!nzchar(name)) name <- sub("\\.[^.]*$", "", basename(path))
  .plat.store(name, basename(path), kind, idType, ids, X)
}

# One platform kept (PlatAdd, PlatFromLayers): duplicate names made unique, features measured in under 3 samples or constant
# left out. key: a feature's match across platforms, given (feature kind), else found from its name (.plat.keys). type: its layer's.
.plat.store <- function(name, file, kind, idType, ids, X, key = NULL, type = NULL) {
  dup <- duplicated(ids)
  if (any(dup)) {   # "x", "x (2)", "x (3)": rows are kept, the names made unique
    k <- ave(seq_along(ids), ids, FUN = seq_along)
    ids[dup] <- paste0(ids[dup], " (", k[dup], ")")
  }
  rownames(X) <- ids
  if (anyDuplicated(colnames(X))) return(.plat.msg("Sample names must be unique."))
  ok <- rowSums(!is.na(X)) >= 3 & apply(X, 1, function(v) stats::var(v, na.rm = TRUE) > 0)
  ok[is.na(ok)] <- FALSE
  X <- X[ok, , drop = FALSE]
  if (nrow(X) < 2) return(.plat.msg("Fewer than 2 features vary between samples."))
  name <- trimws(name)
  ps <- .plat.get()
  if (!kind %in% c("compound", "spectral", "peaks", "feature")) kind <- "compound"
  if (kind %in% c("spectral", "peaks")) idType <- "NA"
  ps$platforms[[name]] <- list(name = name, file = file, kind = kind, idType = idType, data = X, type = type,
                               key = if (!is.null(key)) key[ok], dup = sum(dup), dropped = sum(!ok))
  ps$check <- NULL; ps$sees <- NULL
  .plat.put(ps)
  1L
}

# The layers of one kind as platforms (Harmonization's check; the group's state starts afresh): dataNames, labels (the
# platforms' names) and idTypes (the upload page's). A metabolomics table: its compounds by their uploaded names or IDs
# (matched as the platform upload did), "Not mapped" ones as unidentified peaks; spectra (met_u) as uploaded; another kind by
# its mapped IDs (genes and proteins: Entrez, shown by symbol). Each as uploaded, before Harmonization. Returns 1, or 0.
PlatFromLayers <- function(dataNames, labels, idTypes) {
  PlatReset()
  for (i in seq_along(dataNames)) {
    ds <- readDataset(dataNames[i]); b <- .base.type(ds$type); key <- NULL
    kind <- if (b == "met_u") "spectral" else if (b != "met_t") "feature" else if (identical(idTypes[i], "NA")) "peaks" else "compound"
    ann <- kind == "feature" && !is.null(ds$data.annotated.path) && file.exists(ds$data.annotated.path)
    X <- as.matrix(qs::qread(if (ann) ds$data.annotated.path else ds$data.raw.path)); ids <- rownames(X)
    if (ann && length(ds$enrich_ids)) {   # matched by ID, named by symbol
      key <- ids; sym <- names(ds$enrich_ids)[match(ids, ds$enrich_ids)]
      ids <- ifelse(is.na(sym) | !nzchar(sym), ids, sym)
    }
    if (!identical(.plat.store(labels[i], dataNames[i], kind, idTypes[i], ids, X, key, ds$type), 1L)) return(0L)
  }
  1L
}

.plat.meta <- function() tryCatch(.meta.all(), error = function(e) NULL)   # every sample with metadata, also those some layers lack
# Each platform cleaned (.plat.prep) on all its samples that have metadata, not only those every platform shares: the
# agreement of two platforms then uses all the samples they share, and the shared-sample tables are columns of these.
.plat.prep.own <- function(P, meta) lapply(P, function(p) {
  s <- colnames(p$data); if (!is.null(meta)) s <- intersect(s, rownames(meta))
  .plat.prep(p$data[, s, drop = FALSE], p$kind, tryCatch(.primary.group(s), error = function(e) NULL))
})
.plat.cols <- function(prep, shared) lapply(prep, function(pp) { pp$X <- pp$X[, shared, drop = FALSE]; pp$obs <- pp$obs[, shared, drop = FALSE]; pp })

.plat.is.scaled <- function(X) {
  m <- rowMeans(X, na.rm = TRUE); s <- apply(X, 1, stats::sd, na.rm = TRUE)
  stats::median(abs(m)) < 0.05 && abs(stats::median(s) - 1) < 0.05
}

# ---------------------------------------------------------------- each platform on its own
# Before any check or merge each platform is cleaned on its own, on the samples that are fused (within-block before
# between-block: Campos & Reis 2020; Marshall et al. 2015), so platforms never share a dilution factor or an imputation
# model. A raw compound or peak table gets the Harmonization page's Auto steps for metabolomics (present in >= 80% of the
# samples of a group, PQN, log2, QRILC below detection); a table already normalized keeps its scale, its missing values
# imputed (QRILC). Spectra stay as uploaded (baseline and scatter correction come before upload).
# obs: the cleaned values before imputation, for the agreement and group-difference checks.
.plat.prep <- function(X, kind, grp = NULL) {
  out <- list(X = X, obs = X, state = "spectral", tag = "none", n = c(nrow(X), nrow(X)), imputed = 0)
  if (kind == "spectral") return(out)
  out$state <- .OmicsLayerState(X); obs <- X
  if (identical(out$state, "raw")) {
    obs <- .prefilter.raw(X, "met_t", grp); obs[!is.na(obs) & obs < 0] <- 0
    obs <- PQNNorm(obs); obs[!is.finite(obs) | obs <= 0] <- NA; obs <- log2(obs)
    out$tag <- "pqn_log"
  }
  out$n <- c(nrow(X), nrow(obs)); out$imputed <- round(100 * mean(is.na(obs)), 1)
  out$obs <- obs; out$X <- if (anyNA(obs)) qrilc_impute(obs) else obs
  out
}
.plat.prep.note <- function(pp) {
  if (pp$state == "spectral") return("spectra, used as uploaded")
  steps <- c(if (pp$tag == "pqn_log") c(if (pp$n[2] < pp$n[1]) sprintf("%d of %d features kept (present in 80%% of a group)", pp$n[2], pp$n[1]), "PQN", "log2"),
             if (pp$imputed > 0) sprintf("%s%% missing values imputed (QRILC)", pp$imputed))
  paste0(c(raw = "raw intensities", normalized = "already normalized", scaled = "already scaled",
           uncertain = "unclear whether raw, used as uploaded")[[pp$state]], ": ", if (length(steps)) paste(steps, collapse = ", ") else "used as uploaded")
}
# The table a platform enters the merge or its own layer with: its cleaned values on the shared samples.
.plat.data <- function(ps, p) {
  X <- ps$check$prep[[p]]
  if (is.null(X)) ps$platforms[[p]]$data[, ps$check$shared, drop = FALSE] else X
}

# ---------------------------------------------------------------- matching
# GC-MS style names carry derivatisation and the quantifier ion: "DL-Phenylalanine, TMS derivative (120)",
# "2-Ketoisocaproic acid mo-tms (89)", "Glycerol, 3TMS derivative [miss-ID] (103)". Strip them before
# looking the compound up.
.plat.clean.name <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\s*\\(([0-9]+)\\)$", "", x)                                     # duplicate-row suffix added by PlatAdd
  x <- sub("\\s*\\([0-9.]+\\)$", "", x)                                      # quantifier ion / retention
  x <- gsub("\\s+\\[[^]]*\\]", "", x)                                        # " [miss-ID]", " [a-Linolenic acid?]" (not "[1,1'-Bi...]")
  x <- sub(",?\\s*(\\d*\\s*(TMS|TBDMS|MeOX|MOX|methoxime)[A-Za-z0-9 ,-]*(derivative|deriv\\.?|ether|ester)?.*)$", "", x, ignore.case = TRUE)
  x <- sub("\\s+(mo-)?(tri|di|tetra)?tms$", "", x, ignore.case = TRUE)
  x <- sub(",?\\s*(N,O,O,-)?TMS.*$", "", x)
  trimws(sub("[,;]\\s*$", "", x))
}

# Identifications the table itself marks as uncertain.
.plat.unsure <- function(ids) grepl("miss-?ID|\\?\\s*\\]|\\?\\s*$|\\bunknown\\b|\\btentative\\b", ids, ignore.case = TRUE)

# Common key per feature: HMDB id, else "LIPID:<class>_<C:DB>" (sum composition), else NA.
# level: "species" when the lipid name gives the chains (PC 16:0/18:1), "sum" otherwise.
.plat.keys <- function(p) {
  ids <- rownames(p$data); n <- length(ids)
  key <- rep(NA_character_, n); level <- rep(NA_character_, n)
  if (p$kind == "feature") return(data.frame(feature = ids, key = if (is.null(p$key)) ids else p$key, level = level, stringsAsFactors = FALSE))
  if (p$kind != "compound") return(data.frame(feature = ids, key = key, level = level, stringsAsFactors = FALSE))
  if (p$idType %in% c("hmdb", "kegg", "pubchem", "chebi")) {
    db <- .meta.cmpd.load.safe()
    if (!is.null(db)) {
      col <- switch(p$idType, hmdb = "hmdb_id", kegg = "kegg_id", pubchem = "pubchem_id", chebi = "chebi_id")
      q <- sub("\\s*\\(([0-9]+)\\)$", "", ids)
      if (p$idType == "hmdb") q <- sub("^HMDB0*([0-9]{1,5})$", "HMDB\\1", q, ignore.case = TRUE)
      ref <- as.character(db[[col]])
      if (p$idType == "hmdb") ref <- sub("^HMDB0*([0-9]{1,5})$", "HMDB\\1", ref, ignore.case = TRUE)
      key <- db$hmdb_id[match(tolower(q), tolower(ref))]
    }
  } else if (p$idType == "name") {
    cl <- .plat.clean.name(ids)
    key <- tryCatch(.sg.name2hmdb(cl, loose = TRUE), error = function(e) rep(NA_character_, n))
  }
  lk <- tryCatch(.sg.lipid.key(.plat.clean.name(ids)), error = function(e) rep(NA_character_, n))
  unsure <- .plat.unsure(ids)                       # "[miss-ID]", "[Cyclopropane?]": not matched to a compound
  key[unsure] <- NA; lk[unsure] <- NA
  li <- is.na(key) & !is.na(lk)
  key[li] <- paste0("LIPID:", lk[li])
  level[li] <- ifelse(grepl("[0-9]+:[0-9]+[^/_]*[/_][^/_]*[0-9]+:[0-9]+", ids[li]), "species", "sum")
  data.frame(feature = ids, key = key, level = level, stringsAsFactors = FALSE)
}

.meta.cmpd.load.safe <- function() {
  if (!exists(".meta.cmpd.load", mode = "function")) return(tryCatch(readRDS(.oa.lib.file("compound_db.rds")), error = function(e) NULL))
  .meta.cmpd.load()
}

# ---------------------------------------------------------------- helpers
.plat.z <- function(X) {                 # features z-scored, missing values = feature mean (0)
  X <- X - rowMeans(X, na.rm = TRUE); s <- sqrt(rowSums(X^2, na.rm = TRUE) / pmax(rowSums(!is.na(X)) - 1, 1))
  X <- X / s; X[is.na(X)] <- 0; X
}
.plat.s1 <- function(Z) { d <- svd(Z, nu = 0, nv = 0)$d[1]; if (!is.finite(d) || d <= 0) 1 else d }
.plat.effdim <- function(Z) { e <- svd(Z, nu = 0, nv = 0)$d^2; sum(e)^2 / sum(e^2) }

# Block weight per platform (multiplies its centred features), computed on the values as they are (for a merged layer,
# after the Harmonization page's scaling). none: 1; sqrtp, "equal total variance": 1 / the block's Frobenius norm, the
# block scaling of consensus PCA (Westerhuis et al. 1998), 1/sqrt(p) for autoscaled features; equalsd, "equal sum of
# SDs" (Forshed et al. 2007): 1 / the sum of the features' SDs, 1/p for autoscaled features, so a platform's total
# variance becomes 1/p and the smaller platform dominates; mfa (the default): 1 / first singular value (multiple factor
# analysis, Escofier & Pages 1994), so no platform puts more than 1 behind any one direction.
.plat.weights <- function(Zs, scheme) {
  w <- switch(scheme,
              none = rep(1, length(Zs)),
              sqrtp = vapply(Zs, function(Z) 1 / sqrt(max(sum(Z^2, na.rm = TRUE), 1e-12)), 0),
              equalsd = vapply(Zs, function(Z) 1 / max(sum(apply(Z, 1, stats::sd, na.rm = TRUE), na.rm = TRUE), 1e-12), 0),
              mfa = vapply(Zs, function(Z) 1 / .plat.s1(Z), 0),
              rep(1, length(Zs)))
  stats::setNames(w / exp(mean(log(w))), names(Zs))   # geometric mean 1: same overall size
}

# Share of merged PC1..k carried by each platform (sum of squared loadings), and each PC's variance in
# units of one platform's strongest direction (MFA: about 1 = one platform's own axis, up to the number
# of platforms when all share it).
.plat.share <- function(Zs, w, k = 3) {
  Y <- do.call(rbind, Map(function(Z, a) Z * a, Zs, w))
  blk <- rep(names(Zs), vapply(Zs, nrow, 1L))
  sv <- svd(Y, nu = min(k, nrow(Y)), nv = 0)
  lapply(seq_len(min(k, ncol(sv$u))), function(i) {
    l2 <- sv$u[, i]^2
    list(pc = i, varPct = round(100 * sv$d[i]^2 / sum(sv$d^2), 1),
         share = as.list(round(100 * tapply(l2, blk, sum)[names(Zs)], 1)))
  })
}

# Permutation null of nPerm shuffles, extended to .plat.perm.max when its p falls below 0.1: borderline results get a
# stable p, clear ones cost nothing extra. Still a valid test: a final p <= alpha < 0.1 needs the full run's p <= alpha.
.plat.perm.max <- 999L
.plat.null <- function(o, draw, nPerm) {      # draw(B): B null values
  nul <- draw(nPerm)
  if ((sum(nul >= o) + 1) / (nPerm + 1) < 0.1 && nPerm < .plat.perm.max) nul <- c(nul, draw(.plat.perm.max - nPerm))
  nul
}
.plat.p <- function(nul, o) signif((sum(nul >= o) + 1) / (length(nul) + 1), 2)

# Shuffles of a metadata column x that keep an individual's samples together (.dn.shuffler, util_diffnet.R: whole
# individuals swap a column fixed per individual, others are shuffled within each individual), or NULL when no individual
# has several samples (free shuffles). person: each sample's individual (.person.of) or NULL.
.plat.shuffler <- function(x, person) if (is.null(person) || !anyDuplicated(person)) NULL else .dn.shuffler(x, person)

# Spearman rho of one compound on two platforms, on the samples where both are observed, with its 95% interval (Fisher
# z with the Spearman variance 1.06 / (n - 3), Fieller et al. 1957). Under .plat.min.n samples there is no verdict: at
# n = 5 the interval around 0.5 spans -0.68 to 0.96.
.plat.min.n <- 10L
.plat.rho <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); n <- sum(ok)
  r <- if (n >= .plat.min.n) suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman")) else NA_real_
  if (is.na(r)) return(c(r = NA, lo = NA, hi = NA, n = n))
  z <- atanh(max(min(r, 0.9999), -0.9999)); se <- sqrt(1.06 / (n - 3))
  c(r = r, lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se), n = n)
}

# Wavenumber/position of a spectral feature: the last number in its name ("Met_190 (1235.25)" -> 1235.25,
# "1235.25" -> 1235.25); NA when there is none.
.plat.position <- function(ids) {
  x <- sub("\\s*\\(([0-9]+)\\)$", "", ids)   # duplicate suffix
  m <- regmatches(x, regexpr("[0-9]+(\\.[0-9]+)?(?=[^0-9]*$)", x, perl = TRUE))
  out <- rep(NA_real_, length(ids)); has <- regexpr("[0-9]+(\\.[0-9]+)?(?=[^0-9]*$)", x, perl = TRUE) > 0
  out[has] <- as.numeric(m); out
}

# Spectral regions: runs of neighbouring features (by position, else file order) whose values move
# together (Spearman rho of each neighbour pair >= thr).
.plat.regions <- function(X, thr = 0.8) {
  ids <- rownames(X); pos <- .plat.position(ids)
  stem <- sub("[^A-Za-z].*$", "", ids)                   # "Met" in "Met_190 (1235.25)"
  odd <- stem != names(which.max(table(stem)))           # rows named unlike the bands ("Analyte 852 (266)")
  pos[odd] <- NA
  ord <- if (sum(!is.na(pos)) >= 0.9 * sum(!odd)) order(pos, na.last = TRUE) else c(which(!odd), which(odd))
  Xo <- X[ord, , drop = FALSE]
  if (nrow(Xo) < 2) return(data.frame(feature = ids, region = 1L, stringsAsFactors = FALSE))
  r <- vapply(2:nrow(Xo), function(i) suppressWarnings(stats::cor(Xo[i - 1, ], Xo[i, ], method = "spearman", use = "pairwise.complete.obs")), 0)
  r[is.na(r)] <- 0
  oo <- odd[ord]; r[oo[-1] | oo[-length(oo)]] <- -1     # an odd row is a region of its own
  reg <- cumsum(c(1L, r < thr))
  data.frame(feature = rownames(Xo), region = reg, position = pos[ord], stringsAsFactors = FALSE)
}

.plat.region.label <- function(rg) {
  vapply(split(rg, rg$region), function(d) {
    p <- d$position
    if (nrow(d) == 1) return(d$feature[1])
    if (all(!is.na(p))) sprintf("%s-%s (%d features)", format(round(min(p)), big.mark = ""), format(round(max(p)), big.mark = ""), nrow(d))
    else sprintf("%s .. %s (%d features)", d$feature[1], d$feature[nrow(d)], nrow(d))
  }, "")
}

# A spectral platform for drawing a clicked sample's spectrum over the median and the 5-95% band of all samples:
# the bands in position order (rows named unlike the bands left out), or in file order when the names carry no
# positions; one vector per sample, in the maps' sample order.
.plat.spectrum <- function(X, rg) {
  has <- !is.na(rg$position); byPos <- mean(has) >= 0.9
  f <- if (byPos) rg$feature[has] else rg$feature
  Y <- X[f, , drop = FALSE]
  q <- apply(Y, 1, stats::quantile, c(0.05, 0.5, 0.95), na.rm = TRUE, names = FALSE)
  list(x = I(if (byPos) rg$position[has] else seq_along(f)), byPosition = byPos,
       lo = I(signif(q[1, ], 4)), med = I(signif(q[2, ], 4)), hi = I(signif(q[3, ], 4)),
       y = unname(lapply(seq_len(ncol(Y)), function(j) I(signif(Y[, j], 4)))))
}

# ---------------------------------------------------------------- the samples on each platform
# Metadata columns to test: not id columns; discrete with 2+ groups of 3+ samples (smaller groups left out),
# or numeric with 5+ values. shortcut: the first 8 such columns only, so a wide metadata table cannot slow the
# check down; make it a choice if users need more.
.plat.meta.cols <- function(smp) {
  rdt <- tryCatch(.get.rdt.set(), error = function(e) NULL); meta <- rdt$dataSet$meta.info
  if (is.null(meta)) return(list())
  meta <- meta[smp, setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE]
  types <- rdt$dataSet$meta.types[colnames(meta)]; types[is.na(types)] <- "disc"
  out <- list()
  for (cn in colnames(meta)) {
    v <- trimws(as.character(meta[[cn]])); v[!nzchar(v) | v == "NA"] <- NA
    if (types[[cn]] == "cont") {
      x <- suppressWarnings(as.numeric(v))
      if (sum(!is.na(x)) < 5 || stats::var(x, na.rm = TRUE) == 0) next
    } else {
      tb <- table(v); big <- names(tb)[tb >= 3]
      if (length(big) < 2) next
      x <- factor(ifelse(v %in% big, v, NA))
    }
    out[[cn]] <- list(name = cn, type = unname(types[[cn]]), x = x)
    if (length(out) == 8) break
  }
  out
}

# PERMANOVA R2 of x for Euclidean distances, from the Gram matrix G of the centred samples: the share of the
# variation that lies in the span of x's centred design (orthonormal basis Q).
.plat.r2.test <- function(Y, x, nPerm, person = NULL) {  # Y: samples x features
  ok <- !is.na(x); x <- x[ok]; if (is.factor(x)) x <- droplevels(x)
  Y <- scale(Y[ok, , drop = FALSE], scale = FALSE); G <- tcrossprod(Y); tot <- sum(diag(G))
  Qof <- function(v) qr.Q(qr(scale(stats::model.matrix(~v)[, -1, drop = FALSE], scale = FALSE)))
  Q <- Qof(x); d <- ncol(Q)
  o <- sum(Q * (G %*% Q)) / tot
  # a free shuffle of x permutes the rows of Q; one that moves whole individuals changes the group sizes, so Q is
  # refitted. 100 shuffles per matrix product
  sh <- .plat.shuffler(x, person[ok])
  draw <- function(n) unlist(lapply(split(seq_len(n), ceiling(seq_len(n) / 100)), function(b) {
    Qs <- do.call(cbind, lapply(b, function(i) if (is.null(sh)) Q[sample.int(nrow(Q)), , drop = FALSE] else Qof(sh$draw())))
    colSums(matrix(colSums(Qs * (G %*% Qs)), d)) / tot
  }), use.names = FALSE)
  nul <- .plat.null(o, draw, nPerm)
  list(r2 = round(o, 4), p = .plat.p(nul, o))
}

# The overview's sample maps: each platform's first two axes and the merged table's (MFA weights), and for each metadata
# column the share of each map's spread that goes with it (R2 on the two axes shown; the maps never saw the column, so
# shuffling it tests that share) and of the merged table's whole variation (.plat.primary, .plat.batch.note). person: each
# sample's individual when some have several samples (.person.of), so shuffles keep an individual's samples together;
# NULL otherwise. Zs: z-scored platforms (features x samples, NA = 0) on the shared samples.
.plat.sees <- function(Zs, cols, nPerm = 199, person = NULL) {
  set.seed(1)
  w <- .plat.weights(Zs, "mfa")
  merged <- t(do.call(rbind, Map(function(Z, a) Z * a, Zs, w)))
  maps <- lapply(c(lapply(Zs, t), list(merged = merged)), function(S) {   # S: samples x features
    s <- svd(S, nu = 2, nv = 0); d <- s$d[1:2]
    list(xy = sweep(s$u[, 1:2, drop = FALSE], 2, d, "*"), pct = round(100 * d^2 / sum(s$d^2), 1))
  })
  rows <- lapply(cols, function(cl) {
    o <- list(name = cl$name, type = cl$type, merged = .plat.r2.test(merged, cl$x, nPerm, person),
              map = lapply(maps, function(m) .plat.r2.test(m$xy, cl$x, nPerm, person)),
              values = I(if (is.factor(cl$x)) as.character(cl$x) else cl$x))
    if (cl$type == "disc") o$groups <- I(levels(cl$x))
    o
  })
  list(rows = unname(rows), notes = I(.plat.batch.note(rows)),
       maps = list(samples = I(colnames(Zs[[1]])), panels = unname(Map(function(m, nm) list(name = nm, pct = I(m$pct),
                   x = I(round(m$xy[, 1], 4)), y = I(round(m$xy[, 2], 4))), maps, names(maps)))))
}

# A group column the merged table follows well beyond the first one (the study's own): samples set apart by a batch or
# a study, said in the verdict. shortcut: 1.25 times is a judgement call
.plat.batch.note <- function(rows) {
  if (length(rows) < 2) return(character(0))
  first <- rows[[1]]
  bat <- Filter(function(o) o$type == "disc" && o$merged$p < 0.05 && o$merged$r2 > 1.25 * max(first$merged$r2, 0), rows[-1])
  if (!length(bat)) return(character(0))
  pc <- function(o) sprintf("%.0f%%", 100 * o$merged$r2); nm <- vapply(bat, `[[`, "", "name")
  if (length(bat) == 1) return(sprintf("The samples differ more by %s than by %s (%s vs %s of the merged table's variation): if %s is a batch or a study, remove its effect under Settings, Batch correction, on the Harmonization page.",
                                       nm, first$name, pc(bat[[1]]), pc(first), nm))
  # several (a batch column per platform): one note, each with its share
  lab <- paste0(nm, " (", vapply(bat, pc, ""), ")")
  sprintf("The samples differ more by %s and %s than by %s (%s of the merged table's variation): if these are batches or studies, remove their effects under Settings, Batch correction, on the Harmonization page.",
          paste(lab[-length(lab)], collapse = ", "), lab[length(lab)], first$name, pc(first))
}

# Group difference of one feature in the column the platforms see best: Cohen's d of the second of the two
# largest groups vs the first, or Spearman r for a numeric column.
.plat.effect <- function(v, prim) {
  if (prim$type == "cont") {
    ok <- !is.na(v) & !is.na(prim$x); if (sum(ok) < 5) return(NA_real_)
    return(round(suppressWarnings(stats::cor(v[ok], prim$x[ok], method = "spearman")), 2))
  }
  a <- v[which(prim$x == prim$ref)]; b <- v[which(prim$x == prim$alt)]; a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  s <- sqrt(((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) / (length(a) + length(b) - 2))
  if (!is.finite(s) || s == 0) NA_real_ else round((mean(b) - mean(a)) / s, 2)
}
.plat.effect.status <- function(e, type) {
  e <- e[!is.na(e)]; if (length(e) < 2) return("too few values")
  if (any(abs(e) < if (type == "cont") 0.1 else 0.2)) "small" else if (length(unique(sign(e))) == 1) "same direction" else "opposite"
}
# The column the maps are coloured by and the shared compounds compared in: the study's primary metadata column when it is
# usable; else the one the merged data see best (smallest p, then largest R2), if any is seen at all, a batch never.
.plat.primary <- function(sees, cols) {
  rows <- sees$rows; if (!length(rows)) return(NULL)
  nm <- vapply(rows, `[[`, "", "name"); first <- tryCatch(colnames(.get.rdt.set()$dataSet$meta.info)[1], error = function(e) NULL)
  if (length(first) && first %in% nm) i <- match(first, nm) else {
    p <- vapply(rows, function(o) o$merged$p, 0); r <- vapply(rows, function(o) o$merged$r2, 0)
    o <- order(p, -r); o <- o[!grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", nm[o], ignore.case = TRUE)]
    if (!length(o) || p[o[1]] >= 0.05) return(NULL)
    i <- o[1]
  }
  cl <- cols[[rows[[i]]$name]]
  if (cl$type == "disc") {
    big <- names(sort(table(cl$x), decreasing = TRUE))[1:2]; big <- levels(cl$x)[levels(cl$x) %in% big]
    cl$ref <- big[1]; cl$alt <- big[2]
  }
  cl
}

# Each platform's sample type (serum, urine, ...) read from its name or file: one compound in two sample types is two
# quantities, so it is compared and merged only within one. "" for all when the names do not tell two types apart; "?" for
# a platform whose name says none while others' do (compared with no other). shortcut: read from the names only
# (serum_GC.csv, "Metabolomics (urine_NMR)"); make it a choice per table if users' file names do not say it.
.plat.sample.words <- c(serum = "serum", plasma = "plasma", "whole.?blood|blood" = "blood", "urine|urinary" = "urine",
                        "stool|feces|faeces|fecal|faecal" = "stool", "saliva|salivary" = "saliva", "csf|cerebrospinal" = "CSF",
                        breath = "breath", milk = "milk")
.plat.samples <- function(P) {
  s <- vapply(P, function(p) { nm <- tolower(paste(p$name, p$file))
    hit <- Filter(function(k) grepl(paste0("(^|[^a-z])(", k, ")([^a-z]|$)"), nm), names(.plat.sample.words))
    if (length(hit)) .plat.sample.words[[hit[1]]] else NA_character_ }, "")
  if (length(unique(stats::na.omit(s))) < 2) s[] <- "" else s[is.na(s)] <- "?"
  s
}

# ---------------------------------------------------------------- check
# Compounds measured on more than one platform (cleaned values Xs; Os before imputation, for the agreement) and
# whether they agree: the weakest pair of platforms decides, each pair on the samples both have (Os: each platform's own). Used by the check and by the one-line summary on
# Harmonization (PlatOverlapSummary).
.plat.over <- function(P, Xs, Os, rThresh) {
  nm <- names(P)
  keys <- lapply(nm, function(p) { q <- P[[p]]; q$data <- Xs[[p]]; .plat.keys(q) }); names(keys) <- nm
  mt <- do.call(rbind, Map(function(k, p) if (nrow(k)) cbind(platform = p, k) else NULL, keys, nm))
  # a compound the database cannot name once (no match, or two: L- and D-alanine) matched by its cleaned name when two
  # platforms have it, so it is compared and merged as a shared compound (by: "name")
  nk <- ifelse(is.na(mt$key) & vapply(mt$platform, function(p) P[[p]]$kind == "compound", TRUE), paste0("NAME:", tolower(trimws(.plat.clean.name(mt$feature)))), NA)
  if (any(!is.na(nk))) {
    two <- names(which(tapply(mt$platform[!is.na(nk)], nk[!is.na(nk)], function(v) length(unique(v))) >= 2))
    mt$key[nk %in% two] <- nk[nk %in% two]
  }
  mt <- mt[!is.na(mt$key), , drop = FALSE]
  st <- .plat.samples(P); g <- paste0(st[mt$platform], "|", mt$key)   # a compound in two sample types: two quantities
  cross <- if (nrow(mt)) sum(tapply(st[mt$platform], mt$key, function(v) length(unique(v)) > 1)) else 0L
  multi <- if (nrow(mt)) tapply(mt$platform, g, function(v) length(unique(v))) else integer(0)
  over <- list()
  for (gk in names(multi)[multi >= 2]) {
    rows <- mt[g == gk, , drop = FALSE]; k <- rows$key[1]
    # several features of one platform on one key (GC-MS derivative peaks of one analyte): the most complete one is
    # paired, the others stay as rows of their own
    nmiss <- mapply(function(p, f) sum(is.na(Os[[p]][f, ])), rows$platform, rows$feature)
    rows <- rows[order(nmiss), , drop = FALSE]
    unpaired <- rows$feature[duplicated(rows$platform)]
    rows <- rows[!duplicated(rows$platform), , drop = FALSE]
    levelMix <- length(unique(stats::na.omit(rows$level))) > 1       # lipid sum vs species
    prs <- utils::combn(seq_len(nrow(rows)), 2, simplify = FALSE)
    prs <- Filter(function(ij) rows$platform[ij[1]] != rows$platform[ij[2]], prs)
    agr <- lapply(prs, function(ij) { a <- Os[[rows$platform[ij[1]]]]; b <- Os[[rows$platform[ij[2]]]]; s <- intersect(colnames(a), colnames(b))
      .plat.rho(a[rows$feature[ij[1]], s], b[rows$feature[ij[2]], s]) })
    rr <- vapply(agr, function(a) a[["r"]], 0)
    w <- if (all(is.na(rr))) NA else which.min(rr)            # the weakest pair decides
    q <- if (is.na(w)) c(r = NA, lo = NA, hi = NA, n = max(vapply(agr, function(a) a[["n"]], 0))) else agr[[w]]
    status <- if (levelMix) "lipid level differs" else if (is.na(q[["r"]])) "too few values" else if (q[["r"]] >= rThresh) "agree" else "discordant"
    nm1 <- if (grepl("^(HMDB|LIPID:)", k)) .plat.key.name(k) else sub("\\s*\\(([0-9]+)\\)$", "", rows$feature[1])   # another kind: its name
    by <- if (startsWith(k, "NAME:")) "name" else if (startsWith(k, "LIPID:")) "lipid" else "id"
    over[[length(over) + 1]] <- c(list(key = k, name = nm1, by = by, platforms = I(rows$platform), features = I(rows$feature), status = status,
                                       unpaired = I(unpaired)), .plat.rho.json(q))
  }
  list(keys = keys, over = over, samples = st, cross = cross)
}

# How many compounds on several platforms could be compared, and how many of those agree. over = .plat.over()$over.
.plat.agree <- function(over) {
  st <- vapply(over, `[[`, "", "status")
  list(agreeN = sum(st == "agree"), testedN = sum(st %in% c("agree", "discordant")))
}

# Harmonization's line for a platform upload: c(platforms, compounds on more than one platform, of them compared,
# of them agreeing); the check's own result when it has run, else only the shared-compound part of it (seconds).
PlatOverlapSummary <- function(rThresh = 0.5) {
  ps <- .plat.get(); P <- ps$platforms
  ov <- ps$check$over; Xs <- ps$check$prep
  if (is.null(ps$check)) {
    shared <- Reduce(intersect, lapply(P, function(p) colnames(p$data)))
    meta <- .plat.meta(); if (!is.null(meta)) shared <- intersect(shared, rownames(meta))
    if (length(shared) < 5) return(as.numeric(c(length(P), NA, NA, NA)))
    prep <- .plat.prep.own(P, meta)
    ov <- tryCatch(.plat.over(P, lapply(prep, `[[`, "X"), lapply(prep, `[[`, "obs"), rThresh)$over, error = function(e) list())
  }
  st <- vapply(ov, `[[`, "", "status")
  as.numeric(c(length(P), length(ov), sum(st %in% c("agree", "discordant")), sum(st == "agree")))
}

# Writes the platform-check JSON and keeps the results for PlatMerge. rThresh: agreement needed to
# merge a shared compound (matched by its ID, or by its name when no ID fits it once). Returns 1, or 0.
PlatCheck <- function(fileName, rThresh = 0.5) {
  ps <- .plat.get(); P <- ps$platforms
  if (length(P) < 2) return(.plat.msg("Add at least two platforms."))
  shared <- Reduce(intersect, lapply(P, function(p) colnames(p$data)))
  meta <- .plat.meta()
  if (!is.null(meta)) shared <- intersect(shared, rownames(meta))
  if (length(shared) < 5) return(.plat.msg(paste0("Only ", length(shared), " samples are shared by all platforms", if (!is.null(meta)) " and the metadata", ".")))
  own <- .plat.prep.own(P, meta); prep <- .plat.cols(own, shared)
  Xs <- lapply(prep, `[[`, "X"); Os <- lapply(prep, `[[`, "obs")   # cleaned; and before imputation (agreement), on the shared samples
  Zs <- lapply(Xs, .plat.z)
  nm <- names(P)

  # the sample maps and how each metadata column lies on them; kept until the platforms or the metadata change (a
  # re-check only moves the agreement threshold)
  cols <- .plat.meta.cols(shared)
  person <- tryCatch(.person.of(shared), error = function(e) NULL)
  # "maps2" and person: results saved by an older check (with the per-column partitioning and predictions), or before
  # shuffles kept individuals together, are recomputed
  key <- list(shared, lapply(cols, `[[`, "x"), "maps2", person)
  if (is.null(ps$sees) || !identical(ps$seesKey, key)) { ps$sees <- .plat.sees(Zs, cols, person = person); ps$seesKey <- key }
  prim <- .plat.primary(ps$sees, cols)
  effect <- function(o, pl, fs) {            # o's group difference on each platform, in the column seen best
    if (is.null(prim)) return(o)
    e <- vapply(seq_along(pl), function(i) .plat.effect(Os[[pl[i]]][fs[i], ], prim), 0)
    c(o, list(effect = I(e), effectStatus = .plat.effect.status(e, prim$type)))
  }

  # samples
  smp <- list(shared = length(shared),
              perPlatform = lapply(P, function(p) list(name = p$name, total = ncol(p$data), dropped = length(setdiff(colnames(p$data), shared)))),
              pairs = lapply(utils::combn(nm, 2, simplify = FALSE), function(q) list(a = q[1], b = q[2], n = length(intersect(colnames(own[[q[1]]]$obs), colnames(own[[q[2]]]$obs))))))

  # shared compounds (compound platforms)
  so <- .plat.over(P, lapply(own, `[[`, "X"), lapply(own, `[[`, "obs"), rThresh); keys <- so$keys
  mapped <- vapply(nm, function(p) if (P[[p]]$kind == "compound") sum(!is.na(keys[[p]]$key)) else NA_integer_, 0L)
  unsure <- vapply(nm, function(p) if (P[[p]]$kind == "compound") sum(.plat.unsure(keys[[p]]$feature)) else NA_integer_, 0L)
  over <- lapply(so$over, function(o) effect(o, unclass(o$platforms), unclass(o$features)))

  # redundancy, spectral regions, spectra
  spectra <- list()
  red <- lapply(nm, function(p) {
    o <- list(name = p, kind = P[[p]]$kind, features = nrow(Zs[[p]]), effDim = round(.plat.effdim(Zs[[p]]), 1))
    if (P[[p]]$kind == "spectral") {
      rg <- .plat.regions(Xs[[p]]); lab <- .plat.region.label(rg)
      spectra[[p]] <<- .plat.spectrum(Xs[[p]], rg)
      big <- sort(table(rg$region), decreasing = TRUE)
      o$regions <- length(unique(rg$region))
      o$topRegions <- I(unname(lab[names(big)[seq_len(min(8, length(big)))]]))
    }
    o
  })

  # block weighting diagnostic
  wt <- lapply(c("none", "sqrtp", "equalsd", "mfa"), function(s) {
    w <- .plat.weights(Zs, s)
    list(scheme = s, weights = as.list(round(w, 3)), pcs = .plat.share(Zs, w))
  })

  # the facts for the verdict; the route is the user's choice (no source decides it from the overlap)
  st <- vapply(over, `[[`, "", "status")
  cs <- if (any(vapply(P, `[[`, "", "kind") == "feature")) "features" else "compounds"   # the words below for another kind
  ag <- .plat.agree(over); agreeN <- ag$agreeN; testedN <- ag$testedN
  solo <- sum(vapply(Xs, nrow, 0L)) - length(unlist(lapply(over, `[[`, "features")))   # features no other platform measures
  why <- if (!length(over)) sprintf("The platforms share no %s: each of the %d features is measured by one platform.", cs, solo)
         else if (testedN == 0) sprintf("%d %s are on more than one platform, but fewer than %d samples have values on both, too few to tell whether they agree; the other %d features are measured by one platform each.",
                                        length(over), cs, .plat.min.n, solo)
         else sprintf("%d of the %d %s compared across platforms agree; the other %d features are measured by one platform each.", agreeN, testedN, cs, solo)
  if (any(nzchar(so$samples))) {   # serum and urine tables: a compound is compared and merged within one sample type only
    by <- split(names(so$samples), so$samples)
    why <- paste0(why, " The tables come from ", paste(vapply(names(by), function(s) paste0(if (s == "?") "an unnamed sample type" else s, " (", paste(by[[s]], collapse = ", "), ")"), ""), collapse = " and "),
                  ", as their names say: a compound is compared and merged only within one sample type",
                  if (so$cross) sprintf(" (%d measured in %s are kept apart)", so$cross, if (length(by) == 2) "both" else "more than one"), ".")
  }
  # one table by default; separate layers where one table would lose or mix something, with the reason
  few <- min(vapply(P, function(p) ncol(p$data), 0L))
  apart <- if (any(nzchar(so$samples))) "the tables come from different sample types"
           else if (any(vapply(P, `[[`, "", "kind") == "spectral")) "one of the tables holds spectra, not named compounds"
           else if (length(shared) < 0.8 * few) sprintf("only %d samples are on every platform, and one table can use no others", length(shared))
           else if (testedN >= 5 && agreeN < testedN / 2) sprintf("most shared %s (%d of %d) have different patterns on the platforms. Check that a sample name means the same sample in every table", cs, testedN - agreeN, testedN)
           else ""
  ps$check <- list(shared = shared, over = over, rThresh = rThresh,
                   prep = Xs, miss = lapply(Os, function(O) rowSums(is.na(O))), prepNote = lapply(prep, .plat.prep.note),
                   prepTag = vapply(prep, `[[`, "", "tag"))
  .plat.put(ps)
  out <- list(samples = smp, mapped = as.list(mapped), unsure = as.list(unsure), overlap = over, redundancy = red, weighting = wt,
              sampleMeta = if (!is.null(meta)) lapply(meta[shared, , drop = FALSE], function(v) I(as.character(v))),   # in the maps' sample order
              spectra = spectra, why = why, solo = solo, route = if (nzchar(apart)) "separate" else "merge", routeWhy = apart, rThresh = rThresh, minN = .plat.min.n, sees = ps$sees,
              prep = lapply(prep, .plat.prep.note),
              primary = if (!is.null(prim)) list(name = prim$name, type = prim$type, ref = prim$ref, alt = prim$alt),
              kinds = as.list(vapply(P, `[[`, "", "kind")), noun = sub("s$", "", cs))
  jsonlite::write_json(out, fileName, auto_unbox = TRUE, na = "null", digits = NA)
  1L
}

.plat.rho.json <- function(q) list(rho = if (is.na(q[["r"]])) NA else round(q[["r"]], 2), rhoLo = if (is.na(q[["lo"]])) NA else round(q[["lo"]], 2),
                                     rhoHi = if (is.na(q[["hi"]])) NA else round(q[["hi"]], 2), n = unname(q[["n"]]))

.plat.key.name <- function(k) {
  if (startsWith(k, "LIPID:")) return(sub("^LIPID:", "", sub("_", " ", k)))
  db <- .meta.cmpd.load.safe(); if (is.null(db)) return(k)
  n <- db$name[match(k, db$hmdb_id)]; if (is.na(n)) k else n
}

# ---------------------------------------------------------------- merge (route A)
# One table of every platform's features on the shared samples, written as fileName (first column =
# feature names). overlapRule for compounds on several platforms that agree (rho >= the check's
# threshold): keep (both rows, labelled by platform) | best (the platform with fewer missing values before imputation) |
# average (the default: mean of the standardised values, put back on the best platform's scale; a compound kept twice
# would weigh double in the joint analyses). Platforms enter with their cleaned values (.plat.prep). Discordant,
# or lipid-level-mixed compounds always keep every row (as do the unpaired peaks of a GC-MS analyte). Names used by two platforms get
# " [platform]". The block weighting (none | sqrtp | equalsd | mfa) is not applied to the values: it is
# stored with the layer (PlatAttachBlocks) and applied by .int.data after harmonization's scaling.
# Returns the number of features written, or 0.
PlatMerge <- function(fileName, weighting = "mfa", overlapRule = "average", byName = TRUE) {   # byName: also those matched by name only (the user's choice)
  ps <- .plat.get(); P <- ps$platforms; ck <- ps$check
  if (is.null(ck)) return(.plat.msg("Run the platform check first."))
  sh <- ck$shared
  rows <- list(); blocks <- character(0); src <- character(0)
  used <- list()
  if (overlapRule != "keep") {
    for (o in ck$over) {
      if (o$status != "agree" || (!isTRUE(as.logical(byName)) && identical(o$by, "name"))) next
      fs <- unlist(o$features); pl <- unlist(o$platforms)
      vals <- Map(function(p, f) .plat.data(ps, p)[f, ], pl, fs)
      nmiss <- unlist(Map(function(p, f) { m <- ck$miss[[p]]; if (is.null(m)) sum(is.na(.plat.data(ps, p)[f, ])) else m[[f]] }, pl, fs))
      best <- which.min(nmiss)
      v <- if (overlapRule == "best") vals[[best]] else {
        z <- sapply(vals, function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE))
        m <- rowMeans(z, na.rm = TRUE); b <- vals[[best]]
        m * stats::sd(b, na.rm = TRUE) + mean(b, na.rm = TRUE)
      }
      label <- fs[best]
      rows[[label]] <- v; blocks[label] <- pl[best]
      src[label] <- paste0(if (overlapRule == "best") "best of " else "average of ", paste(pl, collapse = " + "))
      for (i in seq_along(pl)) used[[pl[i]]] <- c(used[[pl[i]]], fs[i])
    }
  }
  allnm <- unlist(lapply(names(P), function(p) setdiff(rownames(.plat.data(ps, p)), used[[p]])))
  clash <- tolower(allnm)[duplicated(tolower(allnm))]
  for (p in names(P)) {
    X <- .plat.data(ps, p); X <- X[setdiff(rownames(X), used[[p]]), , drop = FALSE]
    lab <- rownames(X)
    c2 <- tolower(lab) %in% c(clash, tolower(names(rows)))
    lab[c2] <- paste0(lab[c2], " [", p, "]")
    for (i in seq_along(lab)) { rows[[lab[i]]] <- X[i, ]; blocks[lab[i]] <- p; src[lab[i]] <- p }
  }
  M <- do.call(rbind, rows); rownames(M) <- names(rows)
  out <- data.frame(`#NAME` = rownames(M), M, check.names = FALSE)
  data.table::fwrite(out, fileName)
  ps$merge <- list(file = fileName, blocks = blocks, source = src, weighting = weighting, overlapRule = overlapRule, byName = isTRUE(as.logical(byName)))
  ps$route <- "merged"   # for the analysis summary
  .plat.put(ps)
  nrow(M)
}

# After the merged table is read as a layer (ReadOmicsDataFile renames features with CleanNames):
# store the platform of every feature and the weighting, so .int.data can weight the blocks.
PlatAttachBlocks <- function(dataName, label = "Metabolomics (merged platforms)") {
  ps <- .plat.get(); mg <- ps$merge
  if (is.null(mg)) return(0L)
  ds <- readDataset(dataName)
  orig <- ds$orig.var.nms
  cleaned <- if (!is.null(orig)) names(orig)[match(names(mg$blocks), orig)] else names(mg$blocks)
  cleaned[is.na(cleaned)] <- CleanNames(names(mg$blocks)[is.na(cleaned)], "var_name")
  e <- ds$enrich_ids                                  # annotation renames matched compounds (name -> KEGG id)
  if (!is.null(names(e))) { k <- match(cleaned, names(e)); cleaned[!is.na(k)] <- unname(e[k[!is.na(k)]]) }
  ds$blocks <- stats::setNames(unname(mg$blocks), cleaned)
  ds$block.scheme <- mg$weighting
  ds$readableType <- label
  # a raw platform was normalized on the check: Harmonization must not normalize the platforms together (or log twice)
  if (any(ps$check$prepTag == "pqn_log")) { ds$declared.state <- "normalized"; ds$state.by <- "per platform, on the platform check" }
  RegisterData(ds)
  1L
}

# Back to separate layers after a merge: each platform written as its own table, as it entered the check, on all of its own
# samples (with metadata); Harmonization cleans each layer again. Returns the file names; PlatLayerTypes their types and ID types.
PlatWriteLayers <- function() {
  ps <- .plat.get(); P <- ps$platforms; meta <- .plat.meta()
  files <- vapply(P, function(p) paste0("platform_", gsub("[^A-Za-z0-9]+", "_", p$name), ".csv"), "")
  for (p in names(P)) {
    smp <- colnames(P[[p]]$data); if (!is.null(meta)) smp <- intersect(smp, rownames(meta))
    X <- P[[p]]$data[, smp, drop = FALSE]
    data.table::fwrite(data.frame(`#NAME` = rownames(X), X, check.names = FALSE), files[[p]])
  }
  ps$route <- "layers"; ps$layerPlat <- stats::setNames(names(P), files)   # for the analysis summary, PlatLabelLayer
  .plat.put(ps)
  unname(files)
}

PlatKinds <- function() vapply(.plat.get()$platforms, `[[`, "", "kind", USE.NAMES = FALSE)
# each platform's layer type and the ID type its written table has (another kind: genes and proteins named by symbol)
PlatLayerTypes <- function() unlist(lapply(.plat.get()$platforms, function(p)
  c(p$type, if (p$kind == "feature" && .base.type(p$type) %in% c("rna_b", "prot")) "symbol" else if (p$kind == "feature") "NA" else p$idType)), use.names = FALSE)
PlatIdTypes <- function() vapply(.plat.get()$platforms, `[[`, "", "idType", USE.NAMES = FALSE)

# Readable layer label ("Metabolomics (GC-MS)"), used as the layer's name on the result pages.
# Spectra are used as uploaded: Harmonization must not normalize them as intensities.
PlatLabelLayer <- function(dataName, label) {
  ds <- readDataset(dataName); ds$readableType <- label; ds$platform <- TRUE
  ps <- .plat.get(); p <- unname(ps$layerPlat[dataName])
  if (length(p) == 1 && !is.na(p) && identical(ps$platforms[[p]]$kind, "spectral")) { ds$declared.state <- "normalized"; ds$state.by <- "spectra are used as uploaded" }
  RegisterData(ds); 1L
}

# ---------------------------------------------------------------- block weights for the integration data
# Called by .int.data for a merged layer: z-scales nothing (harmonization did), multiplies each platform's
# rows by its block weight computed on the current data (after filtering and scaling).
.plat.apply.blocks <- function(X, ds) {
  b <- ds$blocks; sch <- ds$block.scheme
  if (is.null(b) || is.null(sch) || sch == "none") return(X)
  g <- b[rownames(X)]
  if (all(is.na(g)) || length(unique(stats::na.omit(g))) < 2) return(X)
  g[is.na(g)] <- ".other"
  X <- as.matrix(X)
  Zs <- lapply(split(seq_len(nrow(X)), g), function(i) { Z <- X[i, , drop = FALSE]; Z[is.na(Z)] <- 0; Z - rowMeans(Z) })
  w <- .plat.weights(Zs, sch)
  X * unname(w[g])
}
