##################################################
## R scripts for OmicsAnalyst
## Description: multiple co-inertia analysis (Meng et al. 2014, BMC Bioinformatics 15:162) of a list of layers with the
##   ade4 package: a centred PCA of each layer, then mcoa over them, which weights each layer by its total inertia
##################################################

# df.list: features x samples tables with the same samples, cia.nf: the number of components. svd = FALSE uses an
# eigendecomposition in place of svd, which is also tried when svd does not converge.
# Returns mcoa (ade4's result, with RV, the layers' RV coefficients, and Tc1, the loadings scaled to unit variance) and
# coa (the layers' PCAs).
perform_mcia <- function(df.list, cia.nf = 2, svd = TRUE){
  X <- lapply(df.list, function(d) t(as.matrix(d)));
  if(is.null(names(X))) names(X) <- paste0("df", seq_along(X));
  if(length(unique(vapply(X, nrow, 1L))) != 1) stop("The layers do not have the same number of samples.");
  bad <- names(X)[!vapply(X, function(x) all(is.finite(x)), TRUE)];
  if(length(bad)) stop("Missing or infinite values in ", paste(bad, collapse = ", "), ".");
  low <- names(X)[vapply(X, function(x) any(colSums(x != min(x)) == 0), TRUE)];
  if(length(low)) stop("Features at the lowest value in every sample in ", paste(low, collapse = ", "), ": remove them first.");

  pcas <- lapply(X, function(x) ade4::dudi.pca(as.data.frame(x), center = TRUE, scale = FALSE, scannf = FALSE, nf = cia.nf));
  kt <- ade4::ktab.list.dudi(pcas);
  fit <- if(svd) tryCatch(ade4::mcoa(kt, nf = cia.nf, scannf = FALSE), error = function(e) NULL);
  if(is.null(fit)){
    # ade4's mcoa, finding this svd first
    f <- ade4::mcoa; environment(f) <- list2env(list(svd = .mcia.svd), parent = environment(ade4::mcoa));
    fit <- f(kt, nf = cia.nf, scannf = FALSE);
  }

  # RV coefficient of two layers: the correlation of their sample cross-product matrices
  G <- lapply(pcas, function(p) tcrossprod(as.matrix(p$tab)));
  M <- vapply(G, as.vector, numeric(length(G[[1]])));
  fit$RV <- crossprod(M) / tcrossprod(sqrt(colSums(M^2)));
  fit$Tlw <- kt$lw; fit$Tcw <- kt$cw; fit$blo <- kt$blo;
  tc <- ade4::scalewt(fit$Tco, wt = kt$cw, center = FALSE, scale = TRUE);
  colnames(tc) <- paste0("Axis", seq_len(ncol(tc))); fit$Tc1 <- tc;
  structure(list(call = match.call(), mcoa = fit, coa = pcas), class = "mcia")
}

# svd through the eigenvectors of x x'
.mcia.svd <- function(x, ...){
  x <- as.matrix(x); e <- eigen(tcrossprod(x), symmetric = TRUE);
  d <- sqrt(pmax(e$values, 1e-30));
  list(d = d, u = e$vectors, v = sweep(crossprod(x, e$vectors), 2, d, "/"))
}
