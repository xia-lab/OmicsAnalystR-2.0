##################################################
## R scripts for OmicsAnalyst
## Description: High-dimensional mediation screening
## Uses HIMA package for simultaneous mediator testing
## Author: OmicsAnalyst Team
###################################################

#' High-dimensional mediation screening
#'
#' Given a single exposure X, all features from a mediator dataset, and an
#' outcome Y, simultaneously tests which mediators significantly transmit
#' the effect of X on Y using penalized regression (HIMA package).
#'
#' Unlike single-pair mediation (one X-M-Y at a time), this screens ALL
#' candidate mediators at once — identifying significant ones automatically.
#'
#' @param exposure     Feature ID of the exposure (from exposure_type dataset)
#' @param exposure_type  Dataset type for exposure (e.g., "rna_b")
#' @param mediator_type  Dataset type for mediator (e.g., "met_t") — ALL features screened
#' @param outcome      Metadata variable name for outcome Y
#' @param lvl1         Reference group (for binary outcomes)
#' @param lvl2         Contrast group (for binary outcomes)
#' @param fdr_alpha    HIMA's sigcut: the Bonferroni-adjusted joint p a mediator must stay below (0.01/0.05/0.1)
#' @return 1 on success, 0 on failure
#'
#' KEY PARAMETER DECISIONS (hardcoded):
#'   penalty = "MCP" -- Minimax concave penalty.
#'     Less biased than LASSO for estimating mediation effects.
#'     LASSO tends to shrink large effects toward zero, which
#'     underestimates the indirect effect. MCP provides nearly
#'     unbiased estimates once features are selected.
#'
#'   scale = TRUE -- Always standardize mediator matrix.
#'     Ensures effect estimates are comparable across mediators
#'     with different measurement scales (e.g., gene counts vs
#'     metabolite concentrations).
#'
#' NOTE: Uses HIMA v2.x formula-based API (hima(Y ~ X, data.pheno, data.M, ...))

HIMA.Screening <- function(exposure,
                           exposure_type,
                           mediator_type,
                           outcome,
                           lvl1 = "",
                           lvl2 = "",
                           fdr_alpha = 0.05) {

  # Validate input feature
  if (is.null(exposure) || exposure == "" || exposure == "null") {
    msg.vec <<- "Please select an exposure feature before running screening."
    return(0)
  }

  mem_start <- as.numeric(pryr::mem_used())
  print(sprintf(">>> HIMA SCREENING START: %.1f MB", mem_start / (1024^2)))

  rdtSet <- .get.rdt.set()
  sel.nms <- names(mdata.all)
  dataSetList <- lapply(sel.nms, readDataset)
  types <- unlist(lapply(dataSetList, function(x) x[["type"]]))

  # Find the datasets matching exposure and mediator types
  exp.idx <- which(types == exposure_type)
  med.idx <- which(types == mediator_type)

  if (length(exp.idx) == 0 || length(med.idx) == 0) {
    msg.vec <<- "Could not find matching datasets for exposure and mediator types."
    return(0)
  }

  exp.dataset <- dataSetList[[exp.idx[1]]]
  med.dataset <- dataSetList[[med.idx[1]]]

  # Extract exposure feature (single X)
  exposure_id <- exp.dataset$enrich_ids[exposure]
  if (is.na(exposure_id) || is.null(exposure_id)) {
    exposure_id <- exposure  # Use as-is if not in enrich_ids
  }

  if (!(exposure_id %in% rownames(exp.dataset$data.proc))) {
    msg.vec <<- paste0("Exposure feature '", exposure, "' not found in dataset.")
    return(0)
  }

  X <- as.numeric(exp.dataset$data.proc[exposure_id, ])

  # Extract ALL mediator features (matrix M, up to 1000)
  M <- t(med.dataset$data.proc)  # samples x features
  n.mediators <- ncol(M)

  print(sprintf("HIMA input: 1 exposure, %d candidate mediators, %d samples",
                n.mediators, nrow(M)))

  # Guard: need enough mediators
  if (n.mediators < 2) {
    msg.vec <<- "HIMA requires at least 2 candidate mediators."
    return(0)
  }

  # Cap at the 1000 mediators most correlated with the exposure (a mediator must move with it; scaled data all have variance 1)
  if (n.mediators > 1000) {
    r <- abs(suppressWarnings(stats::cor(M, X, use = "pairwise.complete.obs")))[, 1]
    top.idx <- order(r, decreasing = TRUE)[1:1000]
    M <- M[, top.idx, drop = FALSE]
    n.mediators <- 1000
    print("Capped mediators at the 1000 most correlated with the exposure")
  }

  # Extract outcome Y
  Y <- rdtSet$dataSet$meta.info[[outcome]][match(rownames(M), rownames(rdtSet$dataSet$meta.info))]

  if (all(is.na(Y))) {
    msg.vec <<- paste0("Outcome variable '", outcome, "' has no matching sample names.")
    return(0)
  }

  # Determine outcome type and encode
  outcome_type <- rdtSet$dataSet$meta.types[outcome]

  if (outcome_type == "disc") {
    # Binary outcome: filter to two groups, encode 0/1
    if (lvl1 == "" || lvl2 == "") {
      msg.vec <<- "Binary outcome requires reference and contrast groups."
      return(0)
    }
    keep <- Y %in% c(lvl1, lvl2)
    X <- X[keep]
    M <- M[keep, , drop = FALSE]
    Y <- Y[keep]
    Y <- ifelse(Y == lvl2, 1, 0)
    Y.family <- "binomial"
  } else {
    Y <- as.numeric(Y)
    Y.family <- "gaussian"
  }

  # Remove rows with NA
  complete <- complete.cases(X, Y, M)
  if (sum(complete) < 10) {
    msg.vec <<- paste0("Only ", sum(complete), " complete samples. HIMA needs at least 10.")
    return(0)
  }
  X <- X[complete]
  Y <- Y[complete]
  M <- M[complete, , drop = FALSE]

  print(sprintf("After filtering: %d samples, %d mediators, outcome=%s",
                length(Y), ncol(M), Y.family))

  # ---- HARDCODED: penalty = "MCP" ----
  # Minimax concave penalty. Less biased than LASSO for mediation effect estimation.
  # LASSO shrinks large effects, underestimating indirect effects.
  # MCP gives nearly unbiased estimates once features pass the selection threshold.
  penalty <- "MCP"

  # ---- HARDCODED: scale = TRUE ----
  # Always standardize mediators for comparable effect size estimates
  # across features measured on different scales (counts, concentrations, etc.)
  do.scale <- TRUE

  tryCatch({
    if (!CheckRPackages("HIMA", "High-dimensional mediation analysis")) {
      return(0)
    }

    # HIMA v2.x formula-based API
    # Build phenotype data frame (outcome + exposure)
    pheno_data <- data.frame(Y = Y, X = X)

    result <- HIMA::hima(
      Y ~ X,
      data.pheno    = pheno_data,
      data.M        = M,
      mediator.type = "gaussian",
      penalty       = penalty,
      scale         = do.scale,
      sigcut        = fdr_alpha,
      verbose       = FALSE
    )

    # HIMA v2.x returns a 'hima' object with: ID, alpha, beta, alpha*beta, rimp, p-value
    if (is.null(result) || length(result$ID) == 0) {
      msg.vec <<- "HIMA found no significant mediators at the current settings."
      rdtSet$hima <- list(
        result = data.frame(),
        exposure = exposure,
        mediator_type = mediator_type,
        outcome = outcome,
        outcome_type = Y.family,
        n.mediators = n.mediators,
        n.samples = length(Y),
        fdr_alpha = fdr_alpha
      )
      .set.rdt.set(rdtSet)
      return(1)
    }

    # Process results from HIMA v2.x format
    mediator_ids <- result$ID

    hima.result <- data.frame(
      mediator_id    = mediator_ids,
      alpha          = signif(result$alpha, 4),                # X -> M effect
      beta           = signif(result$beta, 4),                 # M -> Y effect
      indirect       = signif(result[["alpha*beta"]], 4),      # indirect effect
      pct_mediated   = signif(result$rimp, 2),                 # relative importance %
      p_value        = signif(result[["p-value"]], 4),
      stringsAsFactors = FALSE
    )

    # HIMA 2.x (penalty MCP) returns the raw joint p (the larger of the X->M and M->Y p values) of the mediators whose
    # Bonferroni-adjusted joint p, over those left after its screening, is below sigcut; that count is not returned.
    # p_bonf: the joint p Bonferroni-adjusted over all candidates tested, which is stricter.
    hima.result$p_bonf <- pmin(1, hima.result$p_value * n.mediators)
    hima.result$significant <- TRUE

    # Add human-readable labels
    med.labels <- med.dataset$enrich_ids
    hima.result$mediator_label <- names(med.labels)[match(hima.result$mediator_id, med.labels)]
    # Fallback: use ID if no label found
    na.labels <- is.na(hima.result$mediator_label)
    hima.result$mediator_label[na.labels] <- hima.result$mediator_id[na.labels]

    # Sort by absolute indirect effect (strongest mediators first)
    hima.result <- hima.result[order(abs(hima.result$indirect), decreasing = TRUE), ]

    print(sprintf("HIMA found %d significant mediators (sigcut < %.2f) out of %d tested",
                  nrow(hima.result), fdr_alpha, n.mediators))

    # Save results
    rdtSet$hima <- list(
      result        = hima.result,
      exposure      = exposure,
      exposure_id   = exposure_id,
      mediator_type = mediator_type,
      outcome       = outcome,
      outcome_type  = Y.family,
      n.mediators   = n.mediators,
      n.samples     = length(Y),
      fdr_alpha     = fdr_alpha
    )

    qs::qsave(hima.result, "hima.result.qs")
    .set.rdt.set(rdtSet)

    mem_end <- as.numeric(pryr::mem_used())
    print(sprintf(">>> HIMA SCREENING END: %.1f MB (delta: %.1f MB)",
                  mem_end / (1024^2), (mem_end - mem_start) / (1024^2)))

    return(1)

  }, error = function(e) {
    msg.vec <<- paste0("HIMA screening failed: ", e$message)
    print(paste0("HIMA ERROR: ", e$message))
    return(0)
  })
}


#' Plot HIMA Screening Results (forest plot of indirect effects)
#' Styled to match single-pair mediation plot (point + CI, same color palette)
#' @param imgName image file name
#' @param format image format
#' @param dpi image resolution
#' @export
PlotHIMAScreening <- function(imgName, format = "png", dpi = 72) {

  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$hima) || nrow(rdtSet$hima$result) == 0) {
    print("No HIMA results to plot")
    return(0)
  }

  imgName <- paste0(imgName, "dpi", dpi, ".", format)
  res <- rdtSet$hima$result

  library(ggplot2)

  # Prepare plot data
  plot_data <- data.frame(
    mediator = res$mediator_label,
    indirect = res$indirect,
    alpha    = res$alpha,
    beta     = res$beta,
    pval     = res$p_value,
    rimp     = res$pct_mediated,
    stringsAsFactors = FALSE
  )

  # Order by absolute indirect effect
  plot_data$mediator <- factor(plot_data$mediator,
    levels = rev(plot_data$mediator[order(abs(plot_data$indirect))]))

  # Significance label
  plot_data$sig_label <- ifelse(plot_data$pval < 0.001, "***",
    ifelse(plot_data$pval < 0.01, "**",
      ifelse(plot_data$pval < 0.05, "*", "")))

  n_mediators <- nrow(plot_data)
  plot_height <- max(4, 2 + n_mediators * 0.6)

  # Color palette matching single-pair plot (colorblind-friendly)
  effect_colors <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")

  # Assign color per mediator for visual distinction
  n_colors <- length(effect_colors)
  plot_data$color_group <- effect_colors[((seq_len(n_mediators) - 1) %% n_colors) + 1]
  color_vals <- setNames(plot_data$color_group, as.character(plot_data$mediator))

  p <- ggplot(plot_data, aes(y = mediator, x = indirect, color = mediator)) +
    # Point for indirect effect estimate
    geom_point(size = 4) +
    # Horizontal error bar using alpha and beta paths as visual range
    geom_errorbarh(
      aes(xmin = 0, xmax = indirect),
      height = 0.2,
      linewidth = 0.8
    ) +
    # Zero reference line
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    # Significance stars
    geom_text(
      aes(label = sig_label, x = indirect),
      hjust = ifelse(plot_data$indirect > 0, -0.5, 1.5),
      size = 6,
      color = "black",
      show.legend = FALSE
    ) +
    scale_color_manual(values = color_vals, guide = "none") +
    labs(
      y = "",
      x = "Indirect Effect",
      title = "",
      caption = "* p < 0.05 (statistically significant effect)"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray90"),
      axis.text.y = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 11),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.text = element_text(size = 11)
    )

  ggsave(imgName, plot = p, width = 5, height = plot_height, dpi = dpi, bg = "white")
  return(1)
}


#' Get HIMA results matrix for Java/Arrow transfer
#' Returns a numeric matrix suitable for RDataUtils to read
GetHIMAResults <- function() {
  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$hima) || nrow(rdtSet$hima$result) == 0) {
    return(matrix(nrow = 0, ncol = 0))
  }
  res <- rdtSet$hima$result
  # Return numeric columns as matrix
  num.mat <- as.matrix(res[, c("alpha", "beta", "indirect", "pct_mediated", "p_value", "p_bonf")])
  rownames(num.mat) <- res$mediator_label
  return(num.mat)
}


#' Get HIMA mediator labels (for Java to read separately)
GetHIMALabels <- function() {
  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$hima) || nrow(rdtSet$hima$result) == 0) {
    return(character(0))
  }
  return(rdtSet$hima$result$mediator_label)
}


#' Get HIMA mediator IDs (for linking back to single-pair mediation)
GetHIMAIds <- function() {
  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$hima) || nrow(rdtSet$hima$result) == 0) {
    return(character(0))
  }
  return(rdtSet$hima$result$mediator_id)
}


#############################################################
# Network View HIMA Helper
#############################################################

#' Run HIMA screening from NetworkView
#' Wraps HIMA.Screening(), extracts results, generates plot
#' @param exposure display name of exposure feature
#' @param exposure_type dataset type code (e.g., "rna_b")
#' @param mediator_type dataset type code for mediator screening (e.g., "met_t")
#' @param outcome metadata variable name
#' @param lvl1 reference group for binary outcome ("" for continuous)
#' @param lvl2 contrast group for binary outcome ("" for continuous)
#' @param fdr_alpha HIMA's sigcut (Bonferroni-adjusted joint p; default 0.05)
#' @return newline-delimited result: header line + one line per mediator
#' @export
RunNetworkHIMA <- function(exposure, exposure_type, mediator_type, outcome,
                           lvl1 = "", lvl2 = "", fdr_alpha = 0.05) {
  tryCatch({
    res <- HIMA.Screening(exposure = exposure, exposure_type = exposure_type,
                          mediator_type = mediator_type, outcome = outcome,
                          lvl1 = lvl1, lvl2 = lvl2, fdr_alpha = fdr_alpha)

    if (res != 1) {
      msg <- if (exists("msg.vec") && !is.null(msg.vec)) msg.vec else "HIMA screening failed"
      return(paste0("error||", msg))
    }

    rdtSet <- .get.rdt.set()
    hima.res <- rdtSet$hima

    n.sig <- nrow(hima.res$result)
    n.total <- hima.res$n.mediators
    n.samples <- hima.res$n.samples

    # Generate plot — SVG for crisp display + download (only if significant mediators found)
    imgName <- "network_hima_screening"
    imgFile <- "NA"
    if (n.sig > 0) {
      tryCatch({
        PlotHIMAScreening(imgName, "svg", 72)
        imgFile <- paste0(imgName, "dpi72.svg")
      }, error = function(e) {
        print(paste("HIMA plot warning:", e$message))
      })
    }

    # Header line
    header <- paste("success", n.sig, n.total, n.samples, imgFile, sep = "||")

    # Data rows (one per significant mediator)
    if (n.sig > 0) {
      result.df <- hima.res$result
      rows <- apply(result.df, 1, function(r) {
        paste(r["mediator_label"],
              signif(as.numeric(r["alpha"]), 4),
              signif(as.numeric(r["beta"]), 4),
              signif(as.numeric(r["indirect"]), 4),
              signif(as.numeric(r["pct_mediated"]), 4),
              signif(as.numeric(r["p_value"]), 4),
              signif(as.numeric(r["p_bonf"]), 4),
              sep = "||")
      })
      return(paste(c(header, rows), collapse = "\n"))
    } else {
      return(header)
    }

  }, error = function(e) {
    print(paste("RunNetworkHIMA error:", e$message))
    return(paste0("error||", e$message))
  })
}
