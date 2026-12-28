## The Integration Explorer's 2D views drawn in R (overview3d.js img2d, AjaxCallServlet plot2d): the page writes what a view drew
## to <img.name>.json and this draws the same chart as a PNG in the user's folder, for the Downloads page and the report. The look
## is MetaboAnalyst's (theme_bw: a white panel in a dark frame; points as pch 21, a thin dark outline; names by ggrepel).
## Four kinds:
##  chart:  Plotly's traces as drawn (points or horizontal bars, a colour or one per point, sizes in px), its shapes (lines,
##          circles, filled ellipses), names, axis titles and ranges, and panels (one per feature) when the view has them
##  ridge:  the Functions view, a row per feature set: the spread of its members' values, coloured by the value, a tick each, its FDR
##  loadings: the top loadings as bars, each feature's values (z-scores) by group beside them
##  groups: one feature per panel, its values by the compared column's groups (violin or box), or against a number column
PlotIntegration2D <- function(spec.file, img.name, dpi = 150, format = "png") {
  library(ggplot2);
  sp <- jsonlite::fromJSON(spec.file, simplifyVector = TRUE, simplifyDataFrame = FALSE);
  nz <- function(a, b) if (is.null(a) || length(a) == 0) b else a;
  num <- function(v) as.numeric(unlist(lapply(v, function(x) if (is.null(x)) NA else x)));   # JSON nulls (no value) as NA
  lty <- function(d) switch(nz(d, ""), dash = "dashed", dot = "dotted", "solid");
  th <- theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 13), panel.grid.minor = element_blank(),
                                        legend.title = element_text(face = "bold", size = 10), legend.key = element_blank());
  w <- 8.5; h <- 6.5;
  if (identical(sp$kind, "groups")) {
    vals <- lapply(sp$panels, function(p) num(p$values));
    grp <- unlist(lapply(sp$groups, function(x) if (is.null(x)) NA else as.character(x)));
    titles <- vapply(sp$panels, function(p) paste0(p$title, if (nzchar(nz(p$sub, ""))) paste0("\n", p$sub) else ""), "");
    df <- do.call(rbind, lapply(seq_along(vals), function(k) data.frame(panel = titles[k], value = vals[[k]], group = grp, stringsAsFactors = FALSE)));
    df$panel <- factor(df$panel, levels = unique(titles));
    df <- df[!is.na(df$value) & !is.na(df$group), , drop = FALSE];
    if (length(sp$levels)) {
      df$group <- factor(df$group, levels = sp$levels);
      cols <- setNames(unlist(sp$colors), sp$levels);
      g <- ggplot(df, aes(group, value)) + th + theme(legend.position = "none");
      if (identical(sp$plot, "box")) {
        g <- g + geom_boxplot(aes(fill = group), alpha = 0.35, outlier.shape = NA, width = 0.6);
      } else {
        g <- g + geom_violin(aes(fill = group, colour = group), alpha = 0.3, trim = FALSE) +
          geom_boxplot(width = 0.14, fill = "white", outlier.shape = NA) + scale_colour_manual(values = cols);
      }
      g <- g + geom_jitter(aes(fill = group), shape = 21, colour = "#333333", stroke = 0.2, size = 1.3, width = 0.12, height = 0, alpha = 0.75) +
        scale_fill_manual(values = cols) + labs(x = NULL);
    } else {   # a number column: each feature against it
      df$group <- as.numeric(df$group);
      g <- ggplot(df, aes(group, value)) + th + geom_point(shape = 21, fill = "#4682b4", colour = "#333333", stroke = 0.2, size = 1.5, alpha = 0.8) +
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#333333", linewidth = 0.5) + labs(x = nz(sp$column, ""));
    }
    g <- g + facet_wrap(~panel, ncol = 3, scales = "free_y") + labs(title = nz(sp$title, ""), y = nz(sp$ylab, "")) +
      theme(strip.text = element_text(face = "bold"), strip.background = element_blank());
    np <- length(titles); w <- 10; h <- 1 + 2.6 * ceiling(np / 3);
  } else if (identical(sp$kind, "loadings")) {   # bars and, beside them, each feature's values
    n <- length(sp$load); pn <- factor(c(sp$xlab, sp$vlab), levels = c(sp$xlab, sp$vlab)); lv <- unlist(sp$groups);
    b <- data.frame(y = seq_len(n), x = num(sp$load), fill = unlist(sp$fill), panel = pn[1]);
    Z <- if (is.matrix(sp$z)) sp$z else do.call(rbind, lapply(sp$z, num)); m <- ncol(Z);
    d <- data.frame(y = rep(seq_len(n), each = m), x = as.numeric(t(Z)), panel = pn[2], stringsAsFactors = FALSE);
    if (length(lv)) { d$g <- rep(unlist(sp$group), n); cols <- setNames(unlist(sp$colors), lv); d$fill <- cols[d$g];
      if (length(lv) > 1) d$y <- d$y + (0.27 - 0.54 * (match(d$g, lv) - 1) / (length(lv) - 1)); } else d$fill <- rep(unlist(sp$cols), n);
    d <- d[!is.na(d$x), , drop = FALSE];
    g <- ggplot() + th + geom_vline(xintercept = 0, colour = "#9e9e9e", linewidth = 0.3) + geom_rect(data = b, aes(xmin = pmin(x, 0), xmax = pmax(x, 0), ymin = y - 0.36, ymax = y + 0.36, fill = fill)) +
      geom_point(data = d, aes(x, y, colour = fill), size = 0.7, alpha = if (length(lv)) 0.3 else 0.7);
    if (length(lv)) g <- g + geom_point(data = aggregate(x ~ y + g + fill + panel, d, mean), aes(x, y, fill = fill), shape = 21, colour = "#333333", stroke = 0.3, size = 2.4);
    g <- g + scale_fill_identity() + (if (length(lv)) scale_colour_identity(guide = "legend", breaks = unname(cols), labels = lv, name = NULL) else scale_colour_identity()) +
      guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + facet_grid(~panel, scales = "free_x", switch = "x") +
      scale_y_continuous(breaks = seq_len(n), labels = unlist(sp$names), expand = c(0, 0.3)) + labs(title = nz(sp$title, ""), x = NULL, y = NULL) +
      theme(strip.background = element_blank(), strip.placement = "outside", panel.grid.major.y = element_blank());
    w <- 9.5; h <- max(4, 1.4 + 0.2 * n);
  } else if (identical(sp$kind, "ridge")) {
    n <- length(sp$rows); full <- sp$full; xr <- num(sp$xrange); tall <- 1.75;
    ramp <- grDevices::colorRamp(c("#7fb0d8", "#e3e3e3", "#e58a8d"));
    tint <- function(v) grDevices::rgb(ramp((pmin(pmax(v / full, -1), 1) + 1) / 2), maxColorValue = 255);
    g <- ggplot() + th; nms <- character(n); fdr <- character(n); pass <- logical(n);
    for (i in rev(seq_len(n))) {   # from the top row down: a lower ridge stands in front of the one above it
      r <- sp$rows[[n + 1 - i]]; v <- num(r$x); nms[i] <- paste(strwrap(r$name, 36), collapse = "\n"); pass[i] <- isTRUE(r$pass); fdr[i] <- nz(r$fdr, "");
      g <- g + annotate("segment", x = xr[1], xend = xr[2], y = i, yend = i, colour = "#e0e0e0", linewidth = 0.3);
      if (length(v) >= 3 && diff(range(v)) > 0) {
        d <- stats::density(v, n = 400, from = xr[1], to = xr[2]); hh <- tall * d$y / max(d$y); on <- hh > 0.004 * tall; st <- diff(d$x[1:2]);
        g <- g + annotate("rect", xmin = d$x[on] - st * 0.75, xmax = d$x[on] + st * 0.75, ymin = i, ymax = i + hh[on], fill = if (pass[i]) tint(d$x[on]) else "#ececec") +
          annotate("path", x = d$x[on], y = i + hh[on], colour = "white", linewidth = 0.5);
      }
    }
    for (i in seq_len(n)) {   # the ticks over every ridge
      r <- sp$rows[[n + 1 - i]]; v <- num(r$x);
      dk <- unlist(r$dark) %in% TRUE;
      if (length(v)) g <- g + annotate("segment", x = pmin(pmax(v, xr[1]), xr[2]), xend = pmin(pmax(v, xr[1]), xr[2]), y = i, yend = i + 0.16, colour = "#222222", alpha = ifelse(dk, 0.8, 0.2), linewidth = 0.25);
    }
    g <- g + geom_vline(xintercept = 0, colour = "#333333", linewidth = 0.35, linetype = "dashed") +
      annotate("text", x = xr[2] + 0.12 * diff(xr), y = c(seq_len(n) + 0.17, n + tall + 0.6), label = c(fdr, "FDR"), hjust = 1, size = 3.1, colour = c(ifelse(pass, "#222222", "#999999"), "#666666")) +
      annotate("text", x = xr, y = n + tall + 0.6, label = c(nz(sp$left, ""), nz(sp$right, "")), hjust = c(0, 1), size = 3.3, fontface = "bold", colour = c("#2166ac", "#b2182b")) +
      scale_y_continuous(breaks = seq_len(n), labels = nms, limits = c(0.7, n + tall + 0.9), expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) + coord_cartesian(xlim = xr, clip = "off") +
      labs(title = nz(sp$title, ""), subtitle = paste(strwrap(nz(sp$sub, ""), 105), collapse = "\n"), x = nz(sp$xlab, ""), y = NULL) +
      theme(panel.border = element_blank(), panel.grid = element_blank(), axis.ticks.y = element_blank(), axis.line.x = element_line(colour = "#333333", linewidth = 0.3), plot.title.position = "plot",
            plot.subtitle = element_text(size = 9, colour = "#666666"), plot.margin = margin(8, 60, 6, 6), axis.text.y = element_text(vjust = 0.2, colour = "#222222"));
    h <- min(12, max(4, 2.2 + 0.4 * n));
  } else {
    panels <- unlist(sp$panels);
    pan <- function(k) if (length(panels) && k >= 1) panels[k] else NA;
    g <- ggplot() + th;
    for (s in sp$shapes) {   # under the data, as drawn
      col <- nz(s$color, "#9e9e9e");
      if (s$kind == "v") g <- g + geom_vline(xintercept = s$x, colour = col, linetype = lty(s$dash), linewidth = 0.4);
      if (s$kind == "h") g <- g + geom_hline(yintercept = s$y, colour = col, linetype = lty(s$dash), linewidth = 0.4);
      if (s$kind == "seg") g <- g + annotate("segment", x = s$x0, y = s$y0, xend = s$x1, yend = s$y1, colour = col, linetype = lty(s$dash), linewidth = 0.4);
      if (s$kind == "circle") {
        t <- seq(0, 2 * pi, length.out = 181);
        g <- g + annotate("path", x = (s$x0 + s$x1) / 2 + (s$x1 - s$x0) / 2 * cos(t), y = (s$y0 + s$y1) / 2 + (s$y1 - s$y0) / 2 * sin(t), colour = col, linewidth = 0.4);
      }
      if (s$kind == "poly") g <- g + annotate("polygon", x = num(s$x), y = num(s$y), fill = nz(s$fill, "#999999"), alpha = nz(s$alpha, 0.2), colour = NA);
    }
    keys <- character(0);   # the legend: each named trace's colour -> its name (the fill scale is the colours themselves)
    for (tr in sp$traces) {
      x <- num(tr$x); n <- length(x);
      if (!n) next;
      rep.n <- function(v, d) { v <- nz(v, d); if (length(v) == 1) rep(v, n) else unlist(lapply(v, function(z) if (is.null(z)) d else z)) };
      fill <- rep.n(tr$color, "#999999");
      if (nzchar(nz(tr$name, "")) && length(unique(fill)) == 1 && !fill[1] %in% names(keys)) keys[fill[1]] <- tr$name;
      if (identical(tr$type, "bar")) {
        df <- data.frame(x = x, y = factor(unlist(tr$y), levels = unique(c(unlist(sp$cats), unlist(tr$y)))), fill = fill, stringsAsFactors = FALSE);
        g <- g + geom_col(data = df, aes(x = x, y = y, fill = fill), width = 0.75, orientation = "y");
        next;
      }
      df <- data.frame(x = x, y = num(tr$y), fill = fill, size = num(rep.n(tr$size, 6)) / 3, panel = pan(nz(tr$panel, 0)), stringsAsFactors = FALSE);
      df <- df[!is.na(df$x) & !is.na(df$y), , drop = FALSE];
      if (!nrow(df)) next;   # a legend-only trace: its key is kept above
      if (!is.null(tr$ring)) {   # a feature set's members, ringed
        g <- g + geom_point(data = df, aes(x = x, y = y), shape = 21, fill = NA, colour = tr$ring, stroke = 0.9, size = df$size);
      } else {
        g <- g + geom_point(data = df, aes(x = x, y = y, fill = fill), shape = 21, colour = if (isTRUE(tr$rim)) "#333333" else "transparent", stroke = 0.3,   # NA would drop the points
                            size = df$size, alpha = nz(tr$opacity, 1));
      }
    }
    g <- g + scale_fill_identity(guide = if (isTRUE(sp$legend) && length(keys)) "legend" else "none", breaks = names(keys), labels = unname(keys), name = nz(sp$legendTitle, NULL)) +
      guides(fill = guide_legend(override.aes = list(shape = 21, size = 3, colour = "#333333", alpha = 1)));
    if (!isTRUE(sp$legend) || !length(keys)) g <- g + theme(legend.position = "none");
    labs.df <- if (length(sp$labels)) data.frame(x = num(lapply(sp$labels, `[[`, "x")), y = num(lapply(sp$labels, `[[`, "y")),
                                                 text = vapply(sp$labels, function(l) l$text, ""), stringsAsFactors = FALSE) else NULL;
    if (!is.null(labs.df) && nrow(labs.df)) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        g <- g + ggrepel::geom_text_repel(data = labs.df, aes(x = x, y = y, label = text), size = 3, segment.colour = "grey50", segment.size = 0.3,
                                          min.segment.length = 0, box.padding = 0.4, max.overlaps = Inf, seed = 1);
      } else {
        g <- g + geom_text(data = labs.df, aes(x = x, y = y, label = text), size = 3, vjust = -0.9);
      }
    }
    for (s in sp$texts) g <- g + annotate("text", x = s$x, y = s$y, label = s$text, hjust = s$hjust, vjust = s$vjust, size = 3.2, fontface = "bold", colour = "#333333");
    if (length(panels)) {
      g <- g + facet_wrap(~factor(panel, levels = panels), ncol = nz(sp$ncol, 4)) + theme(strip.text = element_text(face = "bold", hjust = 0), strip.background = element_blank());
      w <- 11; h <- 1.2 + 2.3 * ceiling(length(panels) / nz(sp$ncol, 4));
    }
    xl <- num(sp$xrange); yl <- num(sp$yrange);
    xl <- if (length(xl) == 2) xl else NULL; yl <- if (length(yl) == 2) yl else NULL;
    g <- g + (if (isTRUE(sp$equal)) coord_fixed(ratio = 1, xlim = xl, ylim = yl, expand = is.null(xl)) else coord_cartesian(xlim = xl, ylim = yl, expand = is.null(xl)));
    ends <- function(s) { p <- strsplit(nz(s, ""), " {3,}")[[1]]; if (length(p) == 3) paste0(p[2], "\n", p[1], "   ", p[3]) else nz(s, "") };   # an axis whose ends read as groups: them on a second line
    g <- g + labs(title = nz(sp$title, ""), subtitle = if (nzchar(nz(sp$sub, ""))) paste(strwrap(sp$sub, 85), collapse = "\n") else NULL, x = ends(sp$xlab), y = ends(sp$ylab));
    if (length(sp$cats)) h <- max(h, 1.5 + 0.2 * length(unlist(sp$cats)));
  }
  file <- paste0(img.name, ".", format);
  Cairo::Cairo(file = file, unit = "in", dpi = dpi, width = w, height = h, type = format, bg = "white");
  print(g);
  dev.off();
  return(1);
}
