##################################################
## R scripts for OmicsAnalyst - MEMORY OPTIMIZED
## EXACT RESULTS - NO MEDIATION PACKAGE - OPTIMIZED
## Target: ~40 MB (was 162 MB)
###################################################

#' Perform Mediation Analysis
#' X -> M -> Y: X a feature of the type1 layer (predictor) or, with exposure set, a group column (xlvl1 = 0, xlvl2 = 1);
#' M a feature of the type2 layer; Y the outcome column (a group, lvl1 = 0 and lvl2 = 1, or a number). covs: metadata
#' columns (comma-separated, the analysis plan's) adjusted for in both models.
Mediation.Anal <- function(method = "causal",
                           predictor = "7805",
                           mediator = "51606",
                           outcome = "",
                           lvl1 = "",
                           lvl2 = "",
                           type1,
                           type2,
                           sims = 1000,
                           conf.level = 0.95,
                           covs = "",
                           exposure = "",
                           xlvl1 = "",
                           xlvl2 = "") {
  
  # Memory monitoring
  mem_start <- as.numeric(pryr::mem_used())
  print(sprintf(">>> MEMORY START: %.1f MB", mem_start / (1024^2)))
  
  rdtSet <- .get.rdt.set()
  meta <- rdtSet$dataSet$meta.info
  sel.nms <- names(mdata.all)
  dataSetList <- lapply(sel.nms, readDataset)
  types <- unlist(lapply(dataSetList, function(x) x[["type"]]))
  med.ds <- dataSetList[[match(type2, types)]]

  # M, then X: a feature, or the exposure group coded 0/1
  row.of <- function(ds, f) { id <- unname(ds$enrich_ids[f]); if (is.na(id) && f %in% rownames(ds$data.proc)) id <- f; if (is.na(id)) NULL else as.numeric(ds$data.proc[id, ]) }
  m <- row.of(med.ds, mediator)
  if (is.null(m)) { msg.vec <<- paste0("Mediator '", mediator, "' was not found."); return(0) }
  input_data <- data.frame(M = m, row.names = colnames(med.ds$data.proc))
  if (nzchar(exposure)) {
    if (identical(exposure, outcome)) { msg.vec <<- "The exposure and the outcome must be different columns."; return(0) }
    x <- as.character(meta[[exposure]][match(rownames(input_data), rownames(meta))])
    input_data$X <- ifelse(x == xlvl2, 1, ifelse(x == xlvl1, 0, NA))
  } else {
    pred.ds <- dataSetList[[match(type1, types)]]
    x <- row.of(pred.ds, predictor)
    if (is.null(x)) { msg.vec <<- paste0("Predictor '", predictor, "' was not found."); return(0) }
    input_data$X <- x[match(rownames(input_data), colnames(pred.ds$data.proc))]
  }
  input_data <- input_data[, c("X", "M")]
  input_data$meta <- meta[[outcome]][match(rownames(input_data), rownames(meta))]
  
  if (lvl1 != "" && lvl2 != "") {
    input_data <- input_data[input_data$meta %in% c(lvl1, lvl2), ]
  }
  
  if (rdtSet$dataSet$meta.types[outcome] == "disc") {
    input_data$meta <- ifelse(as.character(input_data$meta) == lvl2, 1, 0)
    outcome_type <- "disc"
  } else {
    input_data$meta <- suppressWarnings(as.numeric(as.character(input_data$meta)))
    outcome_type <- "cont"
  }
  input_data <- .med.add.covs(input_data, covs, rdtSet, c(exposure, outcome))
  used <- attr(input_data, "covs")
  input_data <- input_data[stats::complete.cases(input_data), , drop = FALSE]
  if (nrow(input_data) < 10) { msg.vec <<- paste0("Only ", nrow(input_data), " samples have all of the exposure, mediator, outcome and covariates; mediation needs at least 10."); return(0) }
  
  if (method == "causal") {
    result <- PerformCausalMediationOptimized(
      input_data, outcome_type, sims = sims, boot = TRUE, conf.level = conf.level
    )
  } else if (method == "baron") {
    result <- PerformBaronKenny(input_data, outcome_type, conf.level = conf.level)
  } else {
    stop("Unknown method. Use 'causal' or 'baron'.")
  }
  
  rdtSet$mediation <- list(
    method = method, result = result, predictor = predictor,
    mediator = mediator, outcome = outcome, outcome_type = outcome_type,
    input_data = input_data, covs = used,
    x.levels = if (nzchar(exposure)) c(xlvl1, xlvl2) else c("X at its mean", "X + 1 SD")
  )
  
  .set.rdt.set(rdtSet)
  assign("mediation.result", result, envir = .GlobalEnv)
  
  # Memory monitoring
  mem_end <- as.numeric(pryr::mem_used())
  print(sprintf(">>> MEMORY END: %.1f MB", mem_end / (1024^2)))
  
  print("Mediation analysis completed")
  return(1)
}

# The metadata columns in covs (comma-separated) for dat's samples (rownames) as columns C1, C2, ... (groups as factors,
# numbers as numbers), without those in exclude and those that do not vary; attribute "covs": the columns used.
.med.add.covs <- function(dat, covs, rdtSet, exclude = character(0)) {
  meta <- rdtSet$dataSet$meta.info
  cols <- setdiff(intersect(trimws(strsplit(as.character(covs), ",", fixed = TRUE)[[1]]), colnames(meta)), exclude)
  used <- character(0)
  for (cn in cols) {
    v <- as.character(meta[[cn]][match(rownames(dat), rownames(meta))]); v[v %in% c("", "NA")] <- NA
    v <- if (identical(unname(rdtSet$dataSet$meta.types[cn]), "cont")) suppressWarnings(as.numeric(v)) else factor(v)
    if (length(unique(stats::na.omit(v))) < 2) next
    used <- c(used, cn); dat[[paste0("C", length(used))]] <- v
  }
  attr(dat, "covs") <- used
  dat
}

#' Mediation by the nonparametric bootstrap (Imai, Keele & Tingley 2010; as mediation::mediate with boot = TRUE), used by
#' the Mediation page and the network viewer. input: X, M, Y, then covariates (adjusted for in both models). M is linear;
#' Y linear, or logit for a 0/1 outcome (the mediator is then drawn around its fitted mean). X is a feature (the effects of
#' 0 -> 1, its mean to +1 SD on scaled data) or a 0/1 group. Estimates come from the fit to all samples, CIs (percentile)
#' and p values from sims refits on resampled samples. The same 10 rows for every outcome.
PerformCausalMediationOptimized <- function(input, outcome_type, sims = 1000, boot = TRUE, conf.level = 0.95) {
  
  # Set seed for reproducible results
  set.seed(12345)
  
  names(input)[1:3] <- c("X", "M", "Y")
  bin <- outcome_type == "disc"
  
  if (bin && !all(input$Y %in% c(0, 1))) {
    stop("For a binary outcome, Y must be coded 0/1.")
  }
  input$Y <- as.numeric(as.character(input$Y))
  fM <- stats::reformulate(c("X", names(input)[-(1:3)]), "M")
  fY <- stats::reformulate(c("X", "M", names(input)[-(1:3)]), "Y")
  
  eff <- function(d, k = 1) {
    mM <- stats::lm(fM, data = d)
    mY <- if (bin) suppressWarnings(stats::glm(fY, data = d, family = stats::binomial(link = "logit"))) else stats::lm(fY, data = d)
    d <- d[rep(seq_len(nrow(d)), k), , drop = FALSE]
    e <- if (bin) stats::rnorm(nrow(d), 0, stats::sigma(mM)) else 0   # a linear outcome needs no draw (it cancels)
    m0 <- stats::predict(mM, transform(d, X = 0)) + e
    m1 <- stats::predict(mM, transform(d, X = 1)) + e
    y <- function(x, m) { nd <- d; nd$X <- x; nd$M <- m; stats::predict(mY, nd, type = "response") }
    y00 <- y(0, m0); y01 <- y(0, m1); y10 <- y(1, m0); y11 <- y(1, m1)
    c(d0 = mean(y01 - y00), d1 = mean(y11 - y10), z0 = mean(y10 - y00), z1 = mean(y11 - y01), tau = mean(y11 - y00))
  }
  more <- function(v) c(v, n0 = v[["d0"]] / v[["tau"]], n1 = v[["d1"]] / v[["tau"]], d.avg = (v[["d0"]] + v[["d1"]]) / 2,
                        z.avg = (v[["z0"]] + v[["z1"]]) / 2, n.avg = (v[["d0"]] + v[["d1"]]) / 2 / v[["tau"]])
  
  est <- more(eff(input, if (bin) 50 else 1))   # 50 mediator draws per sample for the estimate
  n <- nrow(input)
  B <- t(vapply(seq_len(sims), function(b) {
    tryCatch(more(eff(input[sample.int(n, n, replace = TRUE), , drop = FALSE])), error = function(e) rep(NA_real_, length(est)))
  }, numeric(length(est))))
  colnames(B) <- names(est)
  
  alpha <- 1 - conf.level
  rows <- c("d0", "d1", "z0", "z1", "tau", "n0", "n1", "d.avg", "z.avg", "n.avg")
  ci <- vapply(rows, function(r) stats::quantile(B[, r], c(alpha / 2, 1 - alpha / 2), na.rm = TRUE, names = FALSE), numeric(2))
  pv <- vapply(rows, function(r) { v <- B[is.finite(B[, r]), r]; if (!length(v)) NA_real_ else min(1, 2 * min(mean(v >= 0), mean(v <= 0))) }, 0)
  
  out_tbl <- data.frame(
    Effect = c(
      "ACME (control)", "ACME (treated)",
      "ADE (control)", "ADE (treated)",
      "Total Effect",
      "Prop. Mediated (control)", "Prop. Mediated (treated)",
      "ACME (average)", "ADE (average)", "Prop. Mediated (average)"
    ),
    Estimate = unname(est[rows]),
    CI.lower = unname(ci[1, ]),
    CI.upper = unname(ci[2, ]),
    p.value = unname(pv),
    stringsAsFactors = FALSE
  )

  return(out_tbl)
}


#' Perform Baron-Kenny Mediation Analysis
#' @param input data frame with X, M, Y columns
#' @param outcome_type "cont" or "disc"
#' @param conf.level confidence level
#' @return results table with Sobel test
PerformBaronKenny <- function(input, outcome_type, conf.level = 0.95) {
  
  # Rename columns (covariates after them are not used here)
  names(input)[1:3] <- c("X", "M", "Y")
  
  # Step 1: Total effect (X -> Y)
  if (outcome_type == "disc") {
    model_total <- glm(Y ~ X, data = input, family = binomial())
  } else {
    model_total <- lm(Y ~ X, data = input)
  }
  coef_c <- coef(summary(model_total))["X", "Estimate"]
  se_c <- coef(summary(model_total))["X", "Std. Error"]
  p_c <- coef(summary(model_total))["X", "Pr(>|t|)"]
  
  # Step 2: X -> M (path a)
  model_a <- lm(M ~ X, data = input)
  coef_a <- coef(summary(model_a))["X", "Estimate"]
  se_a <- coef(summary(model_a))["X", "Std. Error"]
  p_a <- coef(summary(model_a))["X", "Pr(>|t|)"]
  
  # Step 3: X + M -> Y (paths c' and b)
  if (outcome_type == "disc") {
    model_direct <- glm(Y ~ X + M, data = input, family = binomial())
  } else {
    model_direct <- lm(Y ~ X + M, data = input)
  }
  coef_cprime <- coef(summary(model_direct))["X", "Estimate"]
  se_cprime <- coef(summary(model_direct))["X", "Std. Error"]
  p_cprime <- coef(summary(model_direct))["X", "Pr(>|t|)"]
  
  coef_b <- coef(summary(model_direct))["M", "Estimate"]
  se_b <- coef(summary(model_direct))["M", "Std. Error"]
  p_b <- coef(summary(model_direct))["M", "Pr(>|t|)"]
  
  # Indirect effect (ACME) = a * b
  acme <- coef_a * coef_b
  
  # Sobel test for indirect effect
  se_sobel <- sqrt(coef_b^2 * se_a^2 + coef_a^2 * se_b^2)
  z_sobel <- acme / se_sobel
  p_sobel <- 2 * pnorm(-abs(z_sobel))
  
  # Confidence intervals
  alpha <- 1 - conf.level
  crit_val <- qnorm(1 - alpha / 2)
  
  ci_acme <- c(acme - crit_val * se_sobel, acme + crit_val * se_sobel)
  ci_ade <- c(coef_cprime - crit_val * se_cprime, coef_cprime + crit_val * se_cprime)
  ci_total <- c(coef_c - crit_val * se_c, coef_c + crit_val * se_c)
  
  # Proportion mediated
  prop_med <- acme / coef_c
  
  # Results table
  out_tbl <- data.frame(
    Effect = c(
      "ACME (Indirect)", 
      "ADE (Direct)", 
      "Total Effect", 
      "Prop. Mediated",
      "Path a (X -> M)",
      "Path b (M -> Y|X)",
      "Path c (Total)",
      "Path c' (Direct)"
    ),
    
    Estimate = c(
      acme, coef_cprime, coef_c, prop_med,
      coef_a, coef_b, coef_c, coef_cprime
    ),
    
    CI.lower = c(
      ci_acme[1], ci_ade[1], ci_total[1], NA,
      NA, NA, NA, NA
    ),
    
    CI.upper = c(
      ci_acme[2], ci_ade[2], ci_total[2], NA,
      NA, NA, NA, NA
    ),
    
    p.value = c(
      p_sobel, p_cprime, p_c, NA,
      p_a, p_b, p_c, p_cprime
    ),
    
    stringsAsFactors = FALSE
  )
  
  return(out_tbl)
}


#' Plot Mediation Results
#' @param imgName image file name  
#' @param format image format
#' @param dpi image resolution
#' @export
PlotMediationPath <- function(imgName, format = "png", dpi = 72) {

  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$mediation)) {
    print("No mediation results found")
    return(0)
  }
      imgName <- paste0(imgName, "dpi", dpi, ".", format)
 
  results <- rdtSet$mediation$result
  
  # "control" and "treated" are the exposure's two values (X = 0 and 1): its groups, or a feature at its mean and +1 SD
  lvl1 <- "Control"
  lvl2 <- "Treated"
  if (length(rdtSet$mediation$x.levels) == 2) {
    lvl1 <- rdtSet$mediation$x.levels[1]
    lvl2 <- rdtSet$mediation$x.levels[2]
  }
  
  # Filter for main effects (ACME, ADE, Total)
  effect_data <- results[grepl("ACME|ADE|Total", results$Effect), ]
  
  # Create Type factor (what kind of effect)
  effect_data$Type <- factor(
    ifelse(grepl("ACME", effect_data$Effect), "Indirect\n(ACME)",
           ifelse(grepl("ADE", effect_data$Effect), "Direct\n(ADE)", "Total")),
    levels = c("Total", "Direct\n(ADE)", "Indirect\n(ACME)")
  )
  
  # Create Group factor (which comparison group)
  effect_data$Group <- factor(
    ifelse(grepl("control", effect_data$Effect, ignore.case = TRUE), lvl1,
           ifelse(grepl("treated", effect_data$Effect, ignore.case = TRUE), lvl2,
                  ifelse(grepl("average", effect_data$Effect, ignore.case = TRUE), "Average", "Combined"))),
    levels = c(lvl1, lvl2, "Average", "Combined")
  )
  
  # Define colors for each group
  effect_colors <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")
  names(effect_colors) <- c(lvl1, lvl2, "Average", "Combined")
  
  # Load ggplot2
  library(ggplot2)
  
  # Create horizontal effect plot
  p_effects <- ggplot(effect_data, aes(y = Type, x = Estimate, color = Group)) +
    geom_point(position = position_dodge(width = 0.6), size = 4) +
    geom_errorbarh(aes(xmin = CI.lower, xmax = CI.upper), 
                   height = 0.2, 
                   position = position_dodge(width = 0.6),
                   linewidth = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    labs(y = "", x = "Effect Size", title = "", caption = "* indicates p < 0.05 (statistically significant effect)") +
    scale_color_manual(values = effect_colors) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray90"),
      axis.text.y = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 11),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.text = element_text(size = 11)
    ) +
    # Add significance stars
    geom_text(
      aes(label = ifelse(!is.na(p.value) & p.value < 0.05, "*", ""), 
          group = Group),
      position = position_dodge(width = 0.6), 
      hjust = -0.5, 
      size = 6, 
      color = "black",
      show.legend = FALSE
    ) +
    # Set x-axis limits with some padding
    scale_x_continuous(
      limits = c(
        min(effect_data$CI.lower, na.rm = TRUE) - 0.001,
        max(effect_data$CI.upper, na.rm = TRUE) + 0.001
      )
    )
  
  # Save the plot
  ggsave(imgName, plot = p_effects, width = 5, height = 6, dpi = dpi, bg = "white")
  
  return(1)
}


#' Plot Summary of Multiple Mediation Tests
#' @param imgName image file name  
#' @param format image format
#' @param dpi image resolution
#' @export
PlotMediationSummary <- function(imgName, format = "png", dpi = 72) {
  
  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$mediation) || is.null(rdtSet$mediation$all_results)) {
    # Single result case
    return(PlotMediationPath(imgName, format, dpi))
  }
    imgName <- paste0(imgName, "dpi", dpi, ".", format)

  all_results <- rdtSet$mediation$all_results
  
  # Create forest plot of ACME values
  Cairo::Cairo(
    file = imgName, unit = "in", dpi = dpi,
    width = 12, height = max(6, length(all_results) * 0.4),
    type = format, bg = "white"
  )
  
  par(mar = c(5, 12, 4, 2))
  
  # Extract data for plotting
  labels <- sapply(all_results, function(x) paste(x$predictor, "→", x$mediator))
  acme_vals <- sapply(all_results, function(x) x$result$Estimate[1])
  ci_lower <- sapply(all_results, function(x) x$result$CI.lower[1])
  ci_upper <- sapply(all_results, function(x) x$result$CI.upper[1])
  pvals <- sapply(all_results, function(x) x$result$p.value[1])
  
  # Sort by ACME magnitude
  ord <- order(abs(acme_vals), decreasing = TRUE)
  labels <- labels[ord]
  acme_vals <- acme_vals[ord]
  ci_lower <- ci_lower[ord]
  ci_upper <- ci_upper[ord]
  pvals <- pvals[ord]
  
  # Colors based on significance
  colors <- ifelse(pvals < 0.05, "#E74C3C", "#BDC3C7")
  
  # Create plot
  y_pos <- seq_along(labels)
  plot(acme_vals, y_pos, xlim = range(c(ci_lower, ci_upper, 0)), 
       ylim = c(0.5, length(labels) + 0.5),
       pch = 19, col = colors, cex = 1.5,
       xlab = "Average Causal Mediation Effect (ACME)",
       ylab = "", yaxt = "n", main = "Mediation Analysis Summary",
       cex.lab = 1.2, cex.main = 1.5)
  
  # Add confidence intervals
  segments(ci_lower, y_pos, ci_upper, y_pos, col = colors, lwd = 2)
  
  # Add vertical line at 0
  abline(v = 0, lty = 2, col = "#34495E", lwd = 2)
  
  # Add labels
  axis(2, at = y_pos, labels = labels, las = 1, cex.axis = 0.9)
  
  # Add legend
  legend("topright",
         legend = c("Significant (p < 0.05)", "Not Significant"),
         col = c("#E74C3C", "#BDC3C7"),
         pch = 19, cex = 1.1, bty = "n")
  
  dev.off()
  return(1)
}

#' Get features sorted by variance
#' @param datasetName name of the dataset
#' @return vector of feature names sorted by variance (descending)
#' @export
GetFeaturesSortedByVariance <- function(datasetName) {
  
  # Get the dataset using the same approach as Mediation.Anal
  if (!exists("mdata.all")) {
    stop("mdata.all not found. Data may not be loaded.")
  }
  
  sel.nms <- names(mdata.all)
  
  # Find the dataset by matching the name
  dataset_obj <- NULL
  for (nm in sel.nms) {
    if (nm == datasetName || sub("\\.[^.]*$", "", nm) == datasetName) {
      dataset_obj <- readDataset(nm)
      break
    }
  }
  
  if (is.null(dataset_obj)) {
    stop(paste("Dataset", datasetName, "not found. Available:", paste(sel.nms, collapse=", ")))
  }
   # Get the processed data matrix
  data <- dataset_obj$data.proc
  
  if (is.null(data) || nrow(data) == 0) {
    stop(paste("No data found in dataset", datasetName))
  }
  
  # each feature's variance before scaling (after scaling every feature has variance 1)
  feature_vars <- .feature.var(dataset_obj, data)
  
  # Filter out features with zero or NA variance
  valid_features <- feature_vars[feature_vars > 0 & !is.na(feature_vars)]
  
  # Sort by variance (descending)
  sorted_features <- names(sort(valid_features, decreasing = TRUE))
  
  # Limit to top 1000 features if more than 1000
  if (length(sorted_features) > 1000) {
    sorted_features <- sorted_features[1:1000]
  #  print(paste("Limited to top 1000 features with variance > 0 out of", length(feature_vars), "total features"))
  } else {
    print(paste("Returning", length(sorted_features), "features with variance > 0"))
  }
  if(!all(sorted_features %in% names(dataset_obj[["enrich_ids"]]))){

sorted_features <- names(dataset_obj[["enrich_ids"]])[match(sorted_features,dataset_obj[["enrich_ids"]])]
 }  

  return(sorted_features)
}

#' Get features sorted by correlation with a selected feature
#' @param targetDataset name of the target dataset to sort
#' @param sourceDataset name of the source dataset containing the reference feature
#' @param sourceFeature name of the feature to correlate against
#' @return vector of feature names sorted by absolute correlation (descending)
#' @export
GetFeaturesSortedByCorrelation <- function(targetDataset, sourceDataset, sourceFeature) {
  
  if (!exists("mdata.all")) {
    stop("mdata.all not found. Data may not be loaded.")
  }
  
  sel.nms <- names(mdata.all)
  #print(paste("Available datasets:", paste(sel.nms, collapse=", ")))
  #print(paste("Looking for target:", targetDataset, "source:", sourceDataset))
  #print(paste("Source feature:", sourceFeature))
  
  # Helper function to find and load dataset
  find_dataset <- function(name) {
    for (nm in sel.nms) {
      if (nm == name || sub("\\.[^.]*$", "", nm) == name) {
 
        return(readDataset(nm))
      }
    }
    return(NULL)
  }
  
  target_obj <- find_dataset(targetDataset)
  source_obj <- find_dataset(sourceDataset)
  
  if (is.null(target_obj) || is.null(source_obj)) {
    stop(paste("One or both datasets not found. Available:", paste(sel.nms, collapse=", ")))
  }
  
  # Get data matrices
  target_data <- target_obj$data.proc
  source_data <- source_obj$data.proc
   print(paste("First 5 source features:", paste(head(rownames(source_data), 5), collapse=", ")))
  
  # Check if source feature exists
   if(all(sourceFeature %in% names(source_obj[["enrich_ids"]]))){

sourceFeature <-  source_obj[["enrich_ids"]][sourceFeature]
 }  

  if (!(sourceFeature %in% rownames(source_data))) {
    print(paste("ERROR: Feature", sourceFeature, "not found in source dataset"))
    print(paste("Available source features (first 20):", paste(head(rownames(source_data), 20), collapse=", ")))
    stop(paste("Feature", sourceFeature, "not found in", sourceDataset))
  }
  
 # print(paste("Feature", sourceFeature, "FOUND in source dataset!"))
  
  # Get common samples
  common_samples <- intersect(colnames(target_data), colnames(source_data))
  #print(paste("Common samples:", length(common_samples)))
  
  if (length(common_samples) == 0) {
    stop("No common samples between datasets")
  }
  
  # Get source feature values
  source_values <- source_data[sourceFeature, common_samples]
  
  # Calculate correlation with all target features
  target_data_common <- target_data[, common_samples, drop = FALSE]
  #print(paste("Calculating correlations for", nrow(target_data_common), "target features..."))
  
  # Calculate correlations for all features
  source_vals_numeric <- as.numeric(source_values)
  source_var <- var(source_vals_numeric, na.rm = TRUE)
  
  correlations <- apply(target_data_common, 1, function(target_feature) {
    # Convert to numeric
    target_vals_numeric <- as.numeric(target_feature)
    
    # Skip if all NA
    if (all(is.na(target_vals_numeric))) {
      return(NA)
    }
    
    # Calculate variance
    target_var <- var(target_vals_numeric, na.rm = TRUE)
    
    # Skip if no variance (constant values) or source has no variance
    if (is.na(target_var) || target_var == 0 || is.na(source_var) || source_var == 0) {
      return(NA)
    }
    
    tryCatch({
      # Use Pearson correlation
      cor_result <- cor(target_vals_numeric, source_vals_numeric, 
                       method = "pearson", use = "pairwise.complete.obs")
      
      # Check if result is valid
      if (is.na(cor_result) || is.nan(cor_result) || is.infinite(cor_result)) {
        return(NA)
      }
 
      return(cor_result)
    }, error = function(e) {
      return(NA)
    })
  })
  
  # Remove NA correlations
  correlations <- correlations[!is.na(correlations)]
  
  # Debug: print some correlation values
 # print(paste("Correlation range:", min(abs(correlations), na.rm = TRUE), "to", max(abs(correlations), na.rm = TRUE)))
 # print(paste("Top 5 correlations:", paste(head(sort(abs(correlations), decreasing = TRUE), 5), collapse=", ")))
  
  # Sort by absolute correlation (descending)
  sorted_features <- names(sort(abs(correlations), decreasing = TRUE))
  if(!all(sorted_features %in% names(target_obj[["enrich_ids"]]))){

sorted_features <- names(target_obj[["enrich_ids"]])[match(sorted_features,target_obj[["enrich_ids"]])]
 }  
  return(sorted_features)
}

#' Calculate correlation between two features from different datasets
#' @param dataset1 name of first dataset
#' @param feature1 name of feature in first dataset
#' @param dataset2 name of second dataset
#' @param feature2 name of feature in second dataset
#' @return numeric vector c(correlation, p-value)
#' @export
CalculateFeatureCorrelation <- function(dataset1, feature1, dataset2, feature2) {
  
  if (!exists("mdata.all")) {
    return(c(0, 1))
  }
  
  sel.nms <- names(mdata.all)
  
  # Helper function to find and load dataset
  find_dataset <- function(name) {
    for (nm in sel.nms) {
      if (nm == name || sub("\\.[^.]*$", "", nm) == name) {
        return(readDataset(nm))
      }
    }
    return(NULL)
  }
  
  data_obj1 <- find_dataset(dataset1)
  data_obj2 <- find_dataset(dataset2)
  
  if (is.null(data_obj1) || is.null(data_obj2)) {
    return(c(0, 1))
  }
  
  # Get data matrices
  data1 <- data_obj1$data.proc
  data2 <- data_obj2$data.proc
  
  if (!(feature1 %in% rownames(data1))){
feature1 <- data_obj1$enrich_ids[feature1]

  }
  
  if (!(feature2 %in% rownames(data2))){
feature2 <- data_obj2$enrich_ids[feature2]

  }
  # Check if features exist
  if (!(feature1 %in% rownames(data1)) || !(feature2 %in% rownames(data2))) {
    return(c(0, 1))
  }
  
  # Get common samples
  common_samples <- intersect(colnames(data1), colnames(data2))
  if (length(common_samples) == 0) {
    return(c(0, 1))
  }
  
  # Get feature values and convert to numeric
  values1 <- as.numeric(data1[feature1, common_samples])
  values2 <- as.numeric(data2[feature2, common_samples])
  
  # Calculate correlation with proper method
  tryCatch({
    test_result <- cor.test(values1, values2, method = "pearson", use = "pairwise.complete.obs")

    return(c(test_result$estimate, test_result$p.value))
  }, error = function(e) {
    print(paste("Error in CalculateFeatureCorrelation:", e$message))
    return(c(0, 1))
  })
}

#' Get mediation results matrix with Arrow support
#' @return matrix of numeric mediation results
#' @export
GetMediationResultsMatrix <- function() {
  if (!exists("mediation.result")) {
    return(NULL)
  }

  res <- mediation.result
  num_cols <- sapply(res, is.numeric)
  mat <- as.matrix(res[, num_cols, drop = FALSE])

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(mat, "mediation_results_mat.arrow")
  }, error = function(e) {
    warning(paste("Arrow save failed for mediation_results_mat:", e$message))
  })

  return(mat)
}


#############################################################
# Network View Mediation Helpers
#############################################################

#' Get metadata variables, types, levels, and omics type mapping
#' for the network mediation dialog
#' @return delimited string: metaVars || metaLevels || omicsTypeMap
#' @export
GetNetworkMediationSetup <- function() {
  rdtSet <- .get.rdt.set()
  meta.types <- rdtSet$dataSet$meta.types

  # Part 1: metadata variables and types
  # Format: "varName1:disc;;varName2:cont;;..."
  meta.str <- paste(names(meta.types), meta.types, sep = ":", collapse = ";;")

  # Part 2: levels for discrete variables
  # Format: "varName1:lvl1,lvl2,lvl3;;varName2:lvlA,lvlB;;..."
  levels.parts <- c()
  for (vn in names(meta.types)) {
    if (meta.types[vn] == "disc") {
      lvls <- unique(as.character(rdtSet$dataSet$meta.info[[vn]]))
      lvls <- lvls[!is.na(lvls)]
      levels.parts <- c(levels.parts, paste0(vn, ":", paste(lvls, collapse = ",")))
    }
  }
  levels.str <- if (length(levels.parts) > 0) paste(levels.parts, collapse = ";;") else ""

  # Part 3: omics type mapping (readableType:typeCode)
  # Format: "Transcriptomics:rna_b;;Proteomics:prot;;..."
  sel.nms <- names(mdata.all)
  dsList <- lapply(sel.nms, readDataset)
  types.parts <- sapply(dsList, function(ds) {
    readable <- ds$readableType
    if (is.null(readable) || is.na(readable)) readable <- tools::toTitleCase(ds$type)
    paste0(readable, ":", ds$type)
  })
  types.str <- paste(types.parts, collapse = ";;")

  return(paste(meta.str, levels.str, types.str, sep = "||"))
}


#' Run pairwise mediation from NetworkView
#' Wraps Mediation.Anal(), extracts results, generates plot
#' @param predictor display name (key in enrich_ids) of predictor feature
#' @param mediator display name (key in enrich_ids) of mediator feature
#' @param type1 dataset type code for predictor (e.g., "rna_b")
#' @param type2 dataset type code for mediator (e.g., "prot")
#' @param outcome metadata variable name
#' @param lvl1 reference group for binary outcome ("" for continuous)
#' @param lvl2 contrast group for binary outcome ("" for continuous)
#' @param method "causal" or "baron"
#' @param sims bootstrap simulations (default 1000)
#' @param conf.level confidence level (default 0.95)
#' @return delimited result string or error string
#' @export
RunNetworkPairwiseMediation <- function(predictor, mediator, type1, type2,
                                        outcome, lvl1 = "", lvl2 = "",
                                        method = "mediation", sims = 1000,
                                        conf.level = 0.95, covs = "") {
  tryCatch({

    print(sprintf("[NetworkMed] predictor=%s, mediator=%s, type1=%s, type2=%s, outcome=%s, lvl1=%s, lvl2=%s",
                  predictor, mediator, type1, type2, outcome, lvl1, lvl2))

    rdtSet <- .get.rdt.set()
    sel.nms <- names(mdata.all)
    dataSetList <- lapply(sel.nms, readDataset)
    types <- unlist(lapply(dataSetList, function(x) x[["type"]]))
    print(sprintf("[NetworkMed] Available types: %s", paste(types, collapse=", ")))

    idx <- match(c(type1, type2), types)
    if (any(is.na(idx))) {
      return(paste0("error||Cannot find dataset for types: ", type1, ", ", type2,
                     ". Available: ", paste(types, collapse=", ")))
    }
    dataSetList <- dataSetList[idx]

    # Map display names to raw IDs via enrich_ids (names=display, values=raw)
    pred.raw <- dataSetList[[1]]$enrich_ids[predictor]
    med.raw  <- dataSetList[[2]]$enrich_ids[mediator]
    print(sprintf("[NetworkMed] pred.raw=%s, med.raw=%s", pred.raw, med.raw))

    # If display name not found in enrich_ids, try reverse lookup (raw ID lookup)
    if (is.null(pred.raw) || is.na(pred.raw)) {
      # Try: maybe predictor IS the raw ID already
      if (predictor %in% rownames(dataSetList[[1]]$data.proc)) {
        pred.raw <- predictor
      } else {
        # Try reverse: enrich_ids values contain the raw IDs
        rev.match <- which(dataSetList[[1]]$enrich_ids == predictor)
        pred.raw <- if (length(rev.match) > 0) predictor else predictor
      }
    }
    if (is.null(med.raw) || is.na(med.raw)) {
      if (mediator %in% rownames(dataSetList[[2]]$data.proc)) {
        med.raw <- mediator
      } else {
        rev.match <- which(dataSetList[[2]]$enrich_ids == mediator)
        med.raw <- if (length(rev.match) > 0) mediator else mediator
      }
    }

    # Extract data
    if (!(pred.raw %in% rownames(dataSetList[[1]]$data.proc))) {
      return(paste0("error||Predictor '", predictor, "' (raw: ", pred.raw,
                     ") not found in dataset rows"))
    }
    if (!(med.raw %in% rownames(dataSetList[[2]]$data.proc))) {
      return(paste0("error||Mediator '", mediator, "' (raw: ", med.raw,
                     ") not found in dataset rows"))
    }

    pred.vec <- as.numeric(dataSetList[[1]]$data.proc[pred.raw, ])
    med.vec  <- as.numeric(dataSetList[[2]]$data.proc[med.raw, ])

    # Build data frame
    sample.names <- colnames(dataSetList[[1]]$data.proc)
    dat <- data.frame(X = pred.vec, M = med.vec, stringsAsFactors = FALSE)
    rownames(dat) <- sample.names

    # Add outcome — use meta.info column matching outcome variable name
    if (is.null(rdtSet$dataSet$meta.info) || !(outcome %in% colnames(rdtSet$dataSet$meta.info))) {
      return(paste0("error||Outcome variable '", outcome, "' not found in metadata"))
    }
    dat$Y <- rdtSet$dataSet$meta.info[[outcome]][match(rownames(dat), rownames(rdtSet$dataSet$meta.info))]

    # Filter for binary outcome groups
    if (lvl1 != "" && lvl2 != "") {
      dat <- dat[dat$Y %in% c(lvl1, lvl2), ]
    }

    dat <- .med.add.covs(dat, covs, rdtSet, outcome)   # the plan's covariates, in both models as on the Mediation page
    used <- attr(dat, "covs")
    # Remove NAs
    dat <- dat[complete.cases(dat), ]
    print(sprintf("[NetworkMed] Complete samples: %d", nrow(dat)))
    if (nrow(dat) < 10) {
      return("error||Too few complete samples for mediation analysis")
    }

    # Determine outcome type (use isTRUE to handle NA/NULL safely)
    is.disc <- isTRUE(rdtSet$dataSet$meta.types[outcome] == "disc")
    # Also detect from lvl1/lvl2 being provided
    if (!is.disc && lvl1 != "" && lvl2 != "") {
      is.disc <- TRUE
    }
    print(sprintf("[NetworkMed] is.disc=%s", is.disc))

    if (is.disc) {
      dat$Y <- ifelse(dat$Y == lvl2, 1, 0)
    } else {
      dat$Y <- as.numeric(dat$Y)
    }
    outcome_type <- if (is.disc) "disc" else "cont"
    # the Mediation page's estimator (PerformCausalMediationOptimized): the same numbers for the same pair
    tbl <- PerformCausalMediationOptimized(dat, outcome_type, sims = sims, boot = TRUE, conf.level = conf.level)
    row <- function(e) tbl[tbl$Effect == e, ]
    print("[NetworkMed] Mediation complete")

    # Extract results (safe formatter)
    fmt <- function(v) {
      if (is.null(v) || length(v) == 0) return("NA")
      v <- v[1]  # ensure scalar
      if (is.na(v)) return("NA")
      as.character(signif(v, 4))
    }
    acme <- row("ACME (average)"); ade <- row("ADE (average)"); tot <- row("Total Effect")

    acme_est <- fmt(acme$Estimate)
    acme_ci_lo <- fmt(acme$CI.lower)
    acme_ci_hi <- fmt(acme$CI.upper)
    acme_p <- fmt(acme$p.value)

    ade_est <- fmt(ade$Estimate)
    ade_ci_lo <- fmt(ade$CI.lower)
    ade_ci_hi <- fmt(ade$CI.upper)
    ade_p <- fmt(ade$p.value)

    total_est <- fmt(tot$Estimate)
    total_ci_lo <- fmt(tot$CI.lower)
    total_ci_hi <- fmt(tot$CI.upper)
    total_p <- fmt(tot$p.value)

    prop_est <- fmt(row("Prop. Mediated (average)")$Estimate)

    # Store for plotting
    rdtSet$mediation <- list(
      method = "causal", predictor = predictor, mediator = mediator,
      outcome = outcome, outcome_type = outcome_type, result = tbl,
      covs = used, x.levels = c("X at its mean", "X + 1 SD")
    )
    .set.rdt.set(rdtSet)

    # Generate plot — SVG for crisp display + download
    imgName <- "network_mediation_path"
    tryCatch({
      PlotMediationPath(imgName, "svg", 72)
    }, error = function(e) {
      print(paste("Plot generation warning:", e$message))
    })
    imgFile <- paste0(imgName, "dpi72.svg")

    # Return formatted string
    result.str <- paste("success", acme_est, acme_ci_lo, acme_ci_hi, acme_p,
                        ade_est, ade_ci_lo, ade_ci_hi, ade_p,
                        total_est, total_ci_lo, total_ci_hi, total_p,
                        prop_est, imgFile, sep = "||")
    return(result.str)

  }, error = function(e) {
    print(paste("RunNetworkPairwiseMediation error:", e$message))
    return(paste0("error||", e$message))
  })
}
