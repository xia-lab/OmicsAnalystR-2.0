## Self-check for PlotIntegration2D (util_integration_plots.R): each kind of spec the Integration Explorer sends draws a PNG.
## Rscript tools/test_integration_plots.R   (from the OmicsAnalystR folder)
source("R/util_integration_plots.R");
dir <- Sys.getenv("IP2D_DIR", tempfile("ip2d")); dir.create(dir, showWarnings = FALSE); setwd(dir);   # IP2D_DIR: keep the images to look at
set.seed(1); n <- 300; x <- rnorm(n); y <- abs(rnorm(n)) * 4;
cls <- ifelse(y < 2, "#9e9e9e", ifelse(x < 0, "#2166ac", "#b2182b"));
tr <- lapply(unique(cls), function(c) { i <- cls == c; list(type = "scatter", name = c(`#9e9e9e` = "FDR >= 0.05", `#2166ac` = "down", `#b2182b` = "up")[[c]],
  x = x[i], y = y[i], color = c, rim = TRUE, size = 5 + 6 * y[i] / max(y), opacity = 0.85, panel = 0) });
tr[[length(tr) + 1]] <- list(type = "scatter", name = "a set", x = x[1:5], y = y[1:5], ring = "#222222", size = 15);
volcano <- list(kind = "chart", title = "Layer: volcano", xlab = "log2 fold change", ylab = "-log10 p", legend = TRUE, legendTitle = "Sig. features test",
  traces = tr, shapes = list(list(kind = "v", x = 0, color = "#9e9e9e", dash = "dot"), list(kind = "h", y = 2, color = "#444", dash = "dash"),
  list(kind = "circle", x0 = -1, y0 = -1, x1 = 1, y1 = 1, color = "#9e9e9e"), list(kind = "poly", x = cos(seq(0, 6.2, 0.1)), y = 2 + sin(seq(0, 6.2, 0.1)), fill = "#0288D1", alpha = 0.18)),
  labels = lapply(1:8, function(i) list(x = x[i], y = y[i], text = paste0("F", i))), equal = FALSE);
bars <- list(kind = "chart", title = "Layer: top features", xlab = "log2 fold change", ylab = "", legend = FALSE, cats = paste0("g", 1:20),
  traces = list(list(type = "bar", x = seq(-2, 2, length.out = 20), y = paste0("g", 1:20), color = rep(c("#2166ac", "#b2182b"), each = 10))),
  shapes = list(list(kind = "v", x = 0, color = "#9e9e9e")));
facets <- list(kind = "chart", title = "Layer: values vs score", xlab = "Factor 1 score", ylab = "Value", legend = TRUE, legendTitle = "Condition", ncol = 4,
  panels = paste0("feat", 1:8), traces = c(lapply(1:8, function(k) list(type = "scatter", name = "", x = x[1:50], y = y[1:50] + k, color = rep(c("#0288D1", "#F57C00"), 25), size = 4, panel = k)),
  list(list(type = "scatter", name = "Control", x = list(NULL), y = list(NULL), color = "#0288D1"), list(type = "scatter", name = "COVID", x = list(NULL), y = list(NULL), color = "#F57C00"))));
groups <- list(kind = "groups", title = "Layer: by Condition", ylab = "Value", levels = c("Control", "COVID"), colors = c("#0288D1", "#F57C00"), plot = "violin",
  groups = rep(c("Control", "COVID", NA), length.out = 60), panels = lapply(1:4, function(k) list(title = paste0("feat", k), sub = "FDR 1e-3", values = rnorm(60) + k)));
for (nm in c("volcano", "bars", "facets", "groups")) {
  jsonlite::write_json(get(nm), paste0(nm, ".json"), auto_unbox = TRUE, null = "null", digits = NA);
  stopifnot(PlotIntegration2D(paste0(nm, ".json"), nm) == 1, file.exists(paste0(nm, ".png")), file.size(paste0(nm, ".png")) > 10000);
}
cat("PlotIntegration2D: 4 kinds drawn in", dir, "\n");
