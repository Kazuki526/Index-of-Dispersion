#!/usr/bin/env Rscript
#
# Figure 2 (a-h) assembled in one script at its final printed size, so that
# panel sizes and font sizes come out right without rescaling in Illustrator
# (layout follows figure/fig2_pilot.pdf):
#
#   single cell (left)                      multi-region (right)
#   A  selection only (s = 0.5, 1)          E  same, 6 regions x 100 cells
#   B  mutator lineage (x2/x5/x10)          F  same
#   C  spatial (surface_boost x1/x2/x4)     G  same
#   D  five scenarios (log10)               H  same
#
# A-C and E-G share exactly the same panel size (patchwork aligns the panel
# areas; no per-panel legends, titles or captions that would steal space --
# curves are labeled directly instead). D and H are taller (two facets) and
# share one legend at the bottom of the figure.
#
# Input data are the same as the per-panel *_paired.R scripts and
# test_selection_mutation_rate_spatial/plot_five_scenarios_R.R.
#
# Usage:
#   Rscript figure/plot_fig2.R
# Writes figure/fig2.pdf (and figure/fig2.png for a quick look);
# FIG2_ALLFIXED=1 writes figure/fig2_allfixed.pdf/.png instead.
# FIG2_WIDTH / FIG2_HEIGHT (inches) and FIG2_BASE_SIZE (pt) override the size.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]),
  mustWork = TRUE
))
repo_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
rp <- function(...) file.path(repo_dir, ...)

fig_width <- as.numeric(Sys.getenv("FIG2_WIDTH", unset = "7"))
fig_height <- as.numeric(Sys.getenv("FIG2_HEIGHT", unset = "10.2"))
base_size <- as.numeric(Sys.getenv("FIG2_BASE_SIZE", unset = "9"))
label_size <- base_size * 0.9 / ggplot2::.pt   # direct labels, in mm (~0.9 x base)
# FIG2_ALLFIXED=1 -> fig2_allfixed.pdf: b/d/h on a linear R axis (like the
# other panels) and no direct curve labels in d/h; otherwise fig2.pdf keeps
# b/d/h on a log10 axis with direct labels
all_fixed <- identical(Sys.getenv("FIG2_ALLFIXED"), "1")

# ---------------------------------------------------------------- data ----

# one column from every 2-line summary tsv matching a fixed-depth glob
# (recursive list.files is very slow on Lustre)
read_summary_col <- function(glob_pattern, column) {
  files <- Sys.glob(glob_pattern)
  if (length(files) == 0L) stop("No files match: ", glob_pattern)
  vapply(files, function(f) {
    lines <- readLines(f, n = 2L, warn = FALSE)
    header <- strsplit(lines[[1]], "\t", fixed = TRUE)[[1]]
    values <- strsplit(lines[[2]], "\t", fixed = TRUE)[[1]]
    as.numeric(values[match(column, header)])
  }, numeric(1), USE.NAMES = FALSE)
}
read_tasks <- function(dir) {
  files <- Sys.glob(file.path(dir, "*_task[0-9]*.tsv"))
  if (length(files) != 20L) stop("Expected 20 task files under ", dir, ", found ", length(files))
  do.call(rbind, lapply(files, read.delim, check.names = FALSE))
}
star_curve <- function(df, x_max) {
  x <- seq(0, x_max, length.out = 1200)
  data.frame(x = x, density = df * stats::dchisq(df * x, df = df))
}

# single-cell neutral: manuscript parameters (-Chex -k1e6, mu=5), no driver
sc_neutral <- read.delim(rp("test", "single_cell_neutral_manuscript_R_summary_1000.tsv"))$index_of_dispersion
mr_neutral <- read.delim(rp("test_selection", "multi-region", "results",
                            "multi_region_bulk_manuscript_neutral.tsv"))$R

# A: single-cell selection only
a_df <- rbind(
  data.frame(scenario = "Null model", R = sc_neutral),
  do.call(rbind, lapply(c("0.5", "1"), function(s) data.frame(
    scenario = sprintf("s=%s", s),
    R = read_summary_col(rp("test_selection", "results",
                            sprintf("qsub_single_cell_selection_20x50_manuscript_mb%s_mu5", s),
                            "*", "single_cell_selection_summary.tsv"), "index_of_dispersion")
  )))
)
a_levels <- c("Null model", "s=0.5", "s=1")
a_colors <- setNames(c("#D8A500", "#56B4E9", "#0072B2"), a_levels)

# E: multi-region selection only
mr_sel <- function(s) read.delim(rp("test_selection", "multi-region", "results",
                                    sprintf("multi_region_bulk_manuscript_mb%s.tsv", s)))
e_df <- rbind(
  data.frame(scenario = "Null model", R = mr_neutral),
  data.frame(scenario = "s=0.5", R = mr_sel("0.5")$R),
  data.frame(scenario = "s=1", R = mr_sel("1")$R)
)
mr_nsam <- unique(mr_sel("1")$nsam)

# B / F: mutator lineage, no growth advantage
multipliers <- c(2, 5, 10)
b_levels <- c("Null model", sprintf("\u00d7%g", multipliers))
b_colors <- setNames(c("#D8A500", "#90D1F0", "#0072B2", "#332288"), b_levels)
mutator_df <- function(pattern, neutral) rbind(
  data.frame(scenario = "Null model", R = neutral),
  do.call(rbind, lapply(multipliers, function(m) data.frame(
    scenario = sprintf("\u00d7%g", m),
    R = read.delim(rp("test_mutation_rate", "results", sprintf(pattern, m)))$R
  )))
)
# B: mutator lineage on the same manuscript neutral trees (qsub_mutator_lineage_R_manuscript.sh)
b_df <- mutator_df("mutator_lineage_R_summary_manuscript_x%g.tsv", sc_neutral)
f_df <- mutator_df("mutator_lineage_multiregion_R_summary_x%g.tsv", mr_neutral)

# C / G: surface_boost spatial model
c_raw <- read.delim(rp("test_spatial", "results", "spatial_R_summary.tsv"))
g_raw <- do.call(rbind, lapply(Sys.glob(rp("test_spatial", "results",
                                           "spatial_multiregion_R_summary_x*.tsv")), read.delim))
boosts <- sort(unique(c_raw$surface_boost))
c_levels <- sprintf("\u00d7%g", boosts)
c_colors <- setNames(grDevices::colorRampPalette(c("#D8A500", "#56B4E9", "#0072B2", "#332288"))(
  length(boosts)), c_levels)
c_df <- data.frame(scenario = sprintf("\u00d7%g", c_raw$surface_boost), R = c_raw$R)
g_df <- data.frame(scenario = sprintf("\u00d7%g", g_raw$surface_boost), R = g_raw$R)
sc_df <- unique(c_raw$sample_cells) - 1L

# D / H: five scenarios (selection, mutation rate x2, surface_boost x2)
five_levels <- c("Null model", "sel", "sel + mut", "sel + spat", "sel + mut + spat")
five_legend <- c("Null model", "Selection alone", "Selection + higher mutation rate",
                 "Selection + faster surface division", "Selection + both")
# with direct labels on the curves (fig2.pdf), spell out which label is which
if (!all_fixed) five_legend[-1] <- sprintf("%s (%s)", five_legend[-1], five_levels[-1])
five_colors <- setNames(c("#D8A500", "#CC79A7", "#0072B2", "#009E73", "#332288"), five_levels)
five_df <- function(mode, neutral) {
  do.call(rbind, lapply(c("0.5", "1"), function(s) {
    nonsp <- read_tasks(if (mode == "sc") {
      rp("test_selection_mutation_rate", "results", sprintf("mb%s", s))
    } else {
      rp("test_selection_mutation_rate_spatial", "results", sprintf("mr_mb%s_x1", s))
    })
    sp <- read_tasks(rp("test_selection_mutation_rate_spatial", "results",
                        sprintf("%s_mb%s_x2", mode, s)))
    pick <- function(d, m, label) {
      d <- d[d$mu_multiplier == m, , drop = FALSE]
      stopifnot(nrow(d) == 1000L, all(d$R > 0))
      data.frame(s = sprintf("s = %s", s), scenario = label, R = d$R)
    }
    rbind(data.frame(s = sprintf("s = %s", s), scenario = "Null model", R = neutral),
          pick(nonsp, 1, "sel"), pick(nonsp, 2, "sel + mut"),
          pick(sp, 1, "sel + spat"), pick(sp, 2, "sel + mut + spat"))
  }))
}
d_df <- five_df("sc", sc_neutral)
h_df <- five_df("mr", mr_neutral)

# ---------------------------------------------------------------- plots ---

# log-axis panels (b/d/h in fig2.pdf): densities are of log10(R), ticks are R
log_x_title <- "Index of dispersion (R, log10 scale)"
log_y_title <- "Density of log10(R)"

theme_fig <- function() {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size * 0.85, color = "grey20"),
      plot.title = element_text(size = base_size * 1.25, hjust = 0.5, margin = margin(b = 6)),
      plot.tag = element_text(size = base_size * 1.6, face = "bold"),
      strip.background = element_rect(fill = "grey96", color = "grey70"),
      strip.text = element_text(size = base_size, face = "bold"),
      legend.position = "none",
      plot.margin = margin(2, 6, 2, 4)
    )
}

# Label each curve once, at the peak of the density ggplot actually drew;
# sampled points along every curve act as invisible obstacles so that
# ggrepel keeps the text off the lines.
add_peak_labels <- function(p, colors, log_x = FALSE, nudge_frac = 0.12) {
  built <- ggplot_build(p)
  curves <- do.call(rbind, lapply(built$data, function(d) {
    if (!all(c("x", "y", "colour", "PANEL") %in% names(d))) return(NULL)
    d[c("PANEL", "colour", "x", "y")]
  }))
  by_curve <- split(curves, list(curves$PANEL, curves$colour), drop = TRUE)
  peaks <- do.call(rbind, lapply(by_curve, function(d) d[which.max(d$y), , drop = FALSE]))
  peaks <- peaks[peaks$colour %in% colors, , drop = FALSE]
  peaks$label <- names(colors)[match(peaks$colour, colors)]
  obstacles <- do.call(rbind, lapply(by_curve, function(d) {
    d[unique(round(seq(1, nrow(d), length.out = 300))), , drop = FALSE]
  }))
  obstacles$label <- ""
  lab <- rbind(peaks, obstacles)
  if (log_x) lab$x <- 10^lab$x
  facet_vars <- setdiff(names(built$layout$layout), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y"))
  for (v in facet_vars) lab[[v]] <- built$layout$layout[[v]][match(lab$PANEL, built$layout$layout$PANEL)]
  y_top <- ave(peaks$y, peaks$PANEL, FUN = max)
  p + geom_text_repel(
    data = lab, aes(x = x, y = y, label = label, colour = I(colour)),
    inherit.aes = FALSE, show.legend = FALSE, size = label_size, fontface = "bold", lineheight = 0.9,
    nudge_y = c(y_top * nudge_frac, rep(0, nrow(obstacles))),
    box.padding = 0.35, point.padding = 0.2, force = 3, min.segment.length = 0.2,
    segment.size = 0.3, max.overlaps = Inf, max.time = 2, max.iter = 20000, seed = 42
  ) + scale_y_continuous(expand = expansion(mult = c(0.02, 0.22)))
}

density_panel <- function(df, levels, colors, x_max, star_df = NULL, shade = levels[1],
                          log_x = FALSE) {
  df$scenario <- factor(df$scenario, levels = levels)
  p <- ggplot(df, aes(x = R, color = scenario)) +
    geom_density(data = subset(df, scenario %in% shade), aes(fill = scenario),
                 alpha = 0.25, linewidth = 0.6) +
    geom_density(data = subset(df, !scenario %in% shade), linewidth = 0.6)
  if (!is.null(star_df)) {
    p <- p + geom_line(aes(x = x, y = density), data = star_df, inherit.aes = FALSE,
                       color = "black", linewidth = 0.5)
  }
  p <- p +
    scale_color_manual(values = colors, breaks = levels) +
    scale_fill_manual(values = colors, breaks = levels) +
    guides(color = "none", fill = "none") +
    theme_fig()
  if (log_x) {
    # log axis when a small fraction of replicates sits far out in the tail
    p <- p + scale_x_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE,
                                                       drop0trailing = TRUE)) +
      labs(x = log_x_title, y = log_y_title)
  } else {
    p <- p + coord_cartesian(xlim = c(0, x_max)) +
      labs(x = "Index of dispersion (R)", y = "Density")
  }
  add_peak_labels(p, colors, log_x = log_x)
}

five_panel <- function(df) {
  df$scenario <- factor(df$scenario, levels = five_levels)
  df$s <- factor(df$s, levels = c("s = 0.5", "s = 1"))
  p <- ggplot(df, aes(x = R, color = scenario)) +
    geom_density(data = subset(df, scenario == "Null model"), aes(fill = scenario),
                 alpha = 0.2, linewidth = 0.55, n = 1024) +
    geom_density(data = subset(df, scenario != "Null model"), linewidth = 0.6, n = 1024) +
    scale_color_manual(values = five_colors, breaks = five_levels) +
    scale_fill_manual(values = five_colors, breaks = five_levels) +
    guides(color = "none", fill = "none") +
    theme_fig()
  if (all_fixed) {
    # linear R axis; each s gets its own x range (s = 1 reaches R ~ 50)
    return(p + facet_wrap(~ s, ncol = 1, scales = "free") +
             scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.02))) +
             scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
             labs(x = "Index of dispersion (R)", y = "Density"))
  }
  p <- p + facet_wrap(~ s, ncol = 1, scales = "free_y") +
    scale_x_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)) +
    labs(x = log_x_title, y = log_y_title)
  add_peak_labels(p, five_colors, log_x = TRUE, nudge_frac = 0.15)
}

# Legend-only grob for the row underneath a pair of panels: the title says
# what that row varies, the keys spell out each curve's short direct label.
star_label <- "Ideal-star reference"
make_legend <- function(labels, colors, title, ncol = NULL) {
  d <- expand.grid(x = 1:2, k = factor(labels, levels = labels))
  p <- ggplot(d, aes(x, x, color = k)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = setNames(colors, labels), name = title) +
    guides(color = guide_legend(ncol = ncol, byrow = TRUE)) +
    theme_void(base_size = base_size) +
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = base_size, face = "bold", hjust = 0.5,
                                      margin = margin(b = 2)),
          legend.text = element_text(size = base_size * 0.9),
          legend.key.width = grid::unit(0.7, "cm"), legend.key.height = grid::unit(0.3, "cm"),
          legend.key.spacing.x = grid::unit(0.35, "cm"),
          legend.key.spacing.y = grid::unit(0.03, "cm"),
          legend.margin = margin(0, 0, 0, 0))
  g <- ggplotGrob(p)
  wrap_elements(full = g$grobs[[grep("^guide-box-bottom", g$layout$name)]])
}

x_lim <- function(R, q) ceiling(stats::quantile(R, q))

a_xmax <- x_lim(a_df$R, 0.995)
pA <- density_panel(a_df, a_levels, a_colors, a_xmax, star_curve(99, a_xmax)) +
  labs(title = "Single-cell samples", tag = "a")
e_xmax <- x_lim(e_df$R, 0.995)
pE <- density_panel(e_df, a_levels, a_colors, e_xmax, star_curve(mr_nsam - 1L, e_xmax)) +
  labs(title = "Multiregion bulk samples", tag = "e")
legA <- make_legend(
  c("Null model (no driver)", "s = 0.5", "s = 1", star_label),
  c(a_colors, "black"),
  "Subclonal selection: driver clone with birth-rate advantage s"
)

# b: on the manuscript trees only ~7% of replicates sample any descendant of
# the mutator lineage, and those reach R ~ 4-20 (x5/x10), far beyond the
# R ~ 1 bulk -- log axis in fig2.pdf, linear (whole range) in fig2_allfixed.pdf
pB <- density_panel(b_df, b_levels, b_colors, x_lim(b_df$R, 0.995), log_x = !all_fixed) +
  labs(tag = "b")
f_xmax <- as.numeric(stats::quantile(f_df$R, 0.99))
pF <- density_panel(f_df, b_levels, b_colors, round(f_xmax, 1)) + labs(tag = "f")
legB <- make_legend(
  c("Null model (uniform rate)", sprintf("mutation rate ×%g", multipliers)),
  b_colors,
  "Lineage-specific mutation rate: one lineage's passenger mutation rate raised (no growth advantage)"
)

c_xmax <- x_lim(c_df$R, 0.995)
pC <- density_panel(c_df, c_levels, c_colors, c_xmax, star_curve(sc_df, c_xmax)) +
  labs(tag = "c")
g_xmax <- x_lim(g_df$R, 0.995)
pG <- density_panel(g_df, c_levels, c_colors, g_xmax, star_curve(mr_nsam - 1L, g_xmax)) +
  labs(tag = "g")
legC <- make_legend(
  c(ifelse(boosts == 1, "Null model (\u00d71)", sprintf("\u00d7%g", boosts)), star_label),
  c(c_colors, "black"),
  "Spatially structured proliferation: division rate of tumor-surface cells relative to interior cells (no driver)"
)

pD <- five_panel(d_df) + labs(tag = "d")
pH <- five_panel(h_df) + labs(tag = "h")
legD <- make_legend(
  five_legend, five_colors,
  "Combined scenarios: selection s with mutation rate ×2 in the driver clone and/or surface division rate ×2",
  ncol = 2
)

layout <- c(
  area(1, 1), area(1, 2), area(2, 1, 2, 2),
  area(3, 1), area(3, 2), area(4, 1, 4, 2),
  area(5, 1), area(5, 2), area(6, 1, 6, 2),
  area(7, 1), area(7, 2), area(8, 1, 8, 2)
)
leg_h <- as.numeric(Sys.getenv("FIG2_LEGEND_HEIGHT", unset = "0.38"))
fig <- wrap_plots(pA, pE, legA, pB, pF, legB, pC, pG, legC, pD, pH, legD) +
  plot_layout(design = layout,
              heights = grid::unit(c(1, leg_h, 1, leg_h, 1, leg_h, 2.0, leg_h * 1.6),
                                   c("null", "in", "null", "in", "null", "in", "null", "in")))

# cairo_pdf embeds the fonts (and handles the multiplication sign)
out_stem <- if (all_fixed) "fig2_allfixed" else "fig2"
out_pdf <- file.path(script_dir, paste0(out_stem, ".pdf"))
ggsave(out_pdf, fig, width = fig_width, height = fig_height, device = grDevices::cairo_pdf)
message("Wrote figure: ", out_pdf)
out_png <- file.path(script_dir, paste0(out_stem, ".png"))
ggsave(out_png, fig, width = fig_width, height = fig_height, dpi = 150)
message("Wrote preview: ", out_png)
