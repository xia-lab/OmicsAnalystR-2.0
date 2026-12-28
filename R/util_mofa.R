##################################################
## R scripts for OmicsAnalyst
## Description: MOFA (Argelaguet et al. 2020, Genome Biology 21:111). One fit, with one set of options, for the website
##   (_perform_mofa.R), the installed package (reduce.dimension) and the stability check (.fa.refit)
##################################################

# A MOFA2 function: from the installed MOFA2 package, or on the public server from its customized copy (rscripts/mofa_server)
.mofa.fun <- function(nm){
  if(!isTRUE(get0(".on.public.web", envir = globalenv()))) return(getExportedValue("MOFA2", nm));
  if(!exists("run_mofa", envir = globalenv())) for(f in c("mofa_core", "mofa_functions")) source(paste0("../../rscripts/mofa_server/", f, ".R"));
  get(nm, envir = globalenv())
}

# MOFA fits all factors together, so with too few of them separate sources of variation share a factor (MCIA or DIABLO find
# factors one after another, unchanged by how many are asked for). Fit .mofa.fit.k (the most the app shows) and keep up to
# k of those that explain at least 1% of some layer (as MOFA2's drop_factor_threshold = 0.01, but after training, so the 3D
# views still get 3) and more than a factor fitted to that layer's noise would (floor: .layer.noise.floor,
# util_dimreduction.R; 5% for 50 features at n = 120). load_model sorts them by variance.
.mofa.fit.k <- 10L;

# data.list: features x samples per layer, gaps as NA. Each layer's values are scaled to unit variance overall
# (scale_views), so a Pareto-scaled layer beside auto-scaled ones (Harmonization, per layer) is not down-weighted;
# auto-scaled layers are already there. Returns the trained model with the factors that explain nothing still in it.
.mofa.fit <- function(data.list, k = .mofa.fit.k, outfile = "mofa_model.hdf5", seed = NULL){
  data.list <- lapply(data.list, as.matrix);
  unlink(outfile);
  if(isTRUE(get0(".on.public.web", envir = globalenv()))){
    mo <- .mofa.prepare(.mofa.fun, data.list, k, seed);
    suppressMessages(library(dplyr));   # the copy's load_model uses bind_rows
    return(.mofa.fun("run_mofa")(mo, outfile = outfile, save_data = FALSE));
  }
  # In an R process of its own, as on the website: beside the other packages of a session the same fit took over 10
  # minutes in place of one. run_mofa trains, saves to outfile and reads it back without the factors that explain
  # nothing: read again with them.
  why <- tryCatch(callr::r(function(prepare, data.list, k, seed, outfile){
    mo <- prepare(function(nm) getExportedValue("MOFA2", nm), data.list, k, seed);
    MOFA2::run_mofa(mo, outfile = outfile, save_data = FALSE, use_basilisk = TRUE); ""
  }, list(prepare = .mofa.prepare, data.list = data.list, k = k, seed = seed, outfile = outfile), supervise = TRUE), error = conditionMessage);
  if(!file.exists(outfile)) stop("MOFA did not finish. ", why);
  MOFA2::load_model(outfile, remove_inactive_factors = FALSE)
}

# the model to train, made with MOFA2's functions: fun gives one by its name
.mofa.prepare <- function(fun, data.list, k, seed){
  mo <- fun("create_mofa_from_matrix")(data.list);
  data.opts <- fun("get_default_data_options")(mo); data.opts$scale_views <- TRUE;
  model.opts <- fun("get_default_model_options")(mo); model.opts$num_factors <- k;
  train.opts <- fun("get_default_training_options")(mo); if(!is.null(seed)) train.opts$seed <- seed;
  fun("prepare_mofa")(mo, data_options = data.opts, model_options = model.opts, training_options = train.opts)
}

.mofa.keep.factors <- function(model, k, floor = NULL){
  r2 <- model@cache$variance_explained$r2_per_factor[[1]];                  # factors x layers, in %
  lim <- rep(1, ncol(r2));                                                  # no floor (older fits, a layer missing): 1%
  if(length(floor)) lim <- pmax(lim, 100 * unname(floor[colnames(r2)]), na.rm = TRUE);
  keep <- utils::head(which(apply(sweep(r2, 2, lim, ">="), 1, any)), k);
  if(length(keep) < 3) keep <- utils::head(union(keep, seq_len(nrow(r2))), 3);
  if(length(keep) == nrow(r2)) return(model);
  .mofa.fun("subset_factors")(model, sort(keep), recalculate_variance_explained = FALSE)  # renamed Factor1..K
}
