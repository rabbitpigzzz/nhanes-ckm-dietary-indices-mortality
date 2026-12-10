suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(svglite)
  library(ragg)
  library(cowplot)
})

source("analysis/full14_formal/00_common.R")
source("analysis/manuscript/panel_alignment_fixed.R")

# Figure contract
# Core conclusion: the apparent association and prediction leaders are distributed
# across several indices, while calibration slopes remain close within each outcome.
# Evidence roles: A association-rank stability; B paired association ordering;
# C prediction-rank stability; D calibration-slope adequacy.
# Archetype: quantitative 2 x 2 grid. Frozen summaries only; no model or bootstrap refit.

output_dir <- "corrections/full14_prediction_resampling_20261022/submission_update/working"
qa_dir <- "corrections/full14_prediction_resampling_20261022/submission_update/qa"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

stem <- "Supplementary_Figure_04"
width_mm <- 183
height_mm <- 165
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

blue <- "#0072B2"
orange <- "#D55E00"
teal <- "#009E73"
dark <- "#252525"
grey <- "#767676"
heat_low <- "#3B78A8"
heat_high <- "#D07A43"

index_labels <- unname(full14_label[full14])
index_levels <- rev(index_labels)
index_position <- setNames(seq_along(full14), full14)
heatmap_column_labels <- index_labels
heatmap_column_labels[full14 == "mAHEI2010"] <- "mAHEI"
heatmap_column_labels[full14 == "HEI2020"] <- "HEI"
heatmap_column_labels[full14 == "NOVA-UPF"] <- "UPF"

theme_publication <- theme_classic(base_size = 6.8, base_family = "Helvetica") +
  theme(
    axis.line = element_line(linewidth = 0.20, colour = dark),
    axis.ticks = element_line(linewidth = 0.18, colour = dark),
    axis.ticks.length = unit(2.5, "pt"),
    axis.text = element_text(size = 6.7, colour = dark),
    axis.title = element_text(size = 7.0, colour = dark),
    axis.title.x = element_text(margin = margin(t = 4)),
    plot.title = element_text(size = 7.8, face = "bold", colour = dark, hjust = 0.5),
    plot.title.position = "panel",
    plot.tag = element_text(size = 8, face = "bold", colour = dark, hjust = 0, vjust = 1),
    plot.tag.position = c(-0.11, 1.065),
    plot.tag.location = "panel",
    plot.margin = margin(7, 5, 4, 8),
    legend.position = "bottom",
    legend.justification = "center",
    legend.title = element_blank(),
    legend.text = element_text(size = 6.5, colour = dark),
    legend.key.width = unit(8, "pt"),
    legend.key.height = unit(7, "pt"),
    legend.spacing.x = unit(4, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1, "pt"),
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.background = element_blank(),
    legend.box.background = element_blank()
  )

# Frozen input summaries ------------------------------------------------------
association_rank_path <- file.path("results/full14_resampling", "FULL14_ALLCAUSE_ASSOCIATION_BOOTSTRAP.csv")
pairwise_path <- file.path("results/full14_resampling", "FULL14_ALLCAUSE_PAIRED_BETA_DIFFERENCES.csv")
prediction_rank_path <- "corrections/full14_prediction_resampling_20261022/results/FULL14_ALLCAUSE_PREDICTION_RANKS_CORRECTED.csv"
calibration_path <- "corrections/full14_prediction_resampling_20261022/results/FULL14_CALIBRATION_RESAMPLING_CORRECTED.csv"

association_rank <- read.csv(association_rank_path, check.names = FALSE)
pairwise <- read.csv(pairwise_path, check.names = FALSE)
prediction_rank <- read.csv(prediction_rank_path, check.names = FALSE) |>
  rename(rank_first_probability_attempted = rank_first_proportion, rank_top3_probability_attempted = rank_top3_proportion)
calibration <- read.csv(calibration_path, check.names = FALSE)

stopifnot(
  nrow(association_rank) == 14L,
  identical(as.character(association_rank$index), full14),
  all(is.finite(association_rank$rank_first_probability_attempted)),
  all(is.finite(association_rank$rank_top3_probability_attempted)),
  nrow(pairwise) == choose(length(full14), 2L),
  all(pairwise$index_i %in% full14),
  all(pairwise$index_j %in% full14),
  all(is.finite(pairwise$P_beta_i_lt_beta_j_attempted)),
  all(pairwise$P_beta_i_lt_beta_j_attempted >= 0 & pairwise$P_beta_i_lt_beta_j_attempted <= 1),
  nrow(prediction_rank) == 42L,
  all(table(prediction_rank$metric) == 14L),
  all(vapply(split(prediction_rank$index, prediction_rank$metric), identical, logical(1), full14)),
  all(is.finite(prediction_rank$rank_first_probability_attempted))
)

# Panel A: association rank stability ---------------------------------------
panel_a_data <- association_rank |>
  transmute(
    index,
    index_label = factor(index_label, levels = index_levels),
    `Ranked 1st` = rank_first_probability_attempted,
    `Ranked among top 3` = rank_top3_probability_attempted
  ) |>
  pivot_longer(c(`Ranked 1st`, `Ranked among top 3`), names_to = "Rank", values_to = "probability")

panel_a <- ggplot(panel_a_data, aes(probability, index_label, colour = Rank)) +
  geom_point(position = position_dodge(width = 0.42), size = 1.65) +
  scale_x_continuous(
    limits = c(0, 0.70), breaks = seq(0, 0.70, 0.10),
    labels = label_number(scale = 100, accuracy = 1),
    expand = expansion(mult = c(0, 0.015))
  ) +
  scale_y_discrete(
    limits = index_levels, labels = index_levels,
    drop = FALSE, expand = expansion(add = c(0.35, 0.35))
  ) +
  scale_colour_manual(values = c(`Ranked 1st` = blue, `Ranked among top 3` = orange)) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  labs(
    tag = "A",
    title = "Bootstrap stability of association ranking",
    x = "Bootstrap probability (%)",
    y = NULL
  ) +
  theme_publication +
  theme(
    axis.text.y = element_text(size = 6.7, margin = margin(r = 2)),
    legend.position = "bottom",
    legend.justification = "center",
    legend.direction = "horizontal",
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0)
  )

# Panel B: upper-triangular paired probability heatmap ----------------------
# Each frozen row stores P(beta_i < beta_j); index_i always precedes index_j.
stopifnot(all(index_position[pairwise$index_i] < index_position[pairwise$index_j]))
panel_b_data <- pairwise |>
  transmute(
    row_index = index_i,
    column_index = index_j,
    x = unname(index_position[column_index]),
    y = length(full14) + 1L - unname(index_position[row_index]),
    probability = P_beta_i_lt_beta_j_attempted
  )

# A manual tiled probability scale keeps both heatmap and scale fully vector.
bar_data <- data.frame(
  x = seq(4.1, 10.9, length.out = 101),
  y = 15.55,
  probability = seq(0, 1, length.out = 101)
)
bar_ticks <- data.frame(
  x = seq(4.1, 10.9, length.out = 5),
  y = 14.82,
  label = c("0%", "25%", "50%", "75%", "100%")
)
matrix_x_ticks <- data.frame(x = seq_along(full14))
matrix_y_ticks <- data.frame(y = seq_along(full14))

panel_b <- ggplot() +
  geom_tile(
    data = panel_b_data,
    aes(x, y, fill = probability),
    width = 0.94, height = 0.94, colour = "white", linewidth = 0.18
  ) +
  geom_tile(
    data = bar_data,
    aes(x, y, fill = probability),
    width = (10.9 - 4.1) / 100, height = 0.34, colour = NA
  ) +
  annotate("rect", xmin = 4.06, xmax = 10.94, ymin = 15.37, ymax = 15.73,
           fill = NA, colour = grey, linewidth = 0.22) +
  geom_text(data = bar_ticks, aes(x, y, label = label), family = "Helvetica", size = 2.30, colour = dark) +
  annotate("text", x = 7.5, y = 16.40,
           label = "Probability: row estimate < column estimate",
           family = "Helvetica", size = 2.30, colour = dark) +
  geom_segment(aes(x = 0.5, xend = 14.5, y = 0.5, yend = 0.5),
               inherit.aes = FALSE, colour = dark, linewidth = 0.16) +
  geom_segment(aes(x = 0.5, xend = 0.5, y = 0.5, yend = 14.5),
               inherit.aes = FALSE, colour = dark, linewidth = 0.16) +
  geom_segment(data = matrix_x_ticks, aes(x = x, xend = x, y = 0.5, yend = 0.36),
               inherit.aes = FALSE, colour = dark, linewidth = 0.16) +
  geom_segment(data = matrix_y_ticks, aes(x = 0.5, xend = 0.36, y = y, yend = y),
               inherit.aes = FALSE, colour = dark, linewidth = 0.16) +
  scale_fill_gradient2(low = heat_low, mid = "white", high = heat_high, midpoint = 0.5, limits = c(0, 1), guide = "none") +
  scale_x_continuous(
    limits = c(0.3, 14.5), breaks = seq_along(full14), labels = heatmap_column_labels,
    expand = expansion(mult = 0),
    guide = guide_axis(angle = 60, n.dodge = 1)
  ) +
  scale_y_continuous(
    limits = c(0.3, 16.90), breaks = rev(seq_along(full14)), labels = index_labels,
    expand = expansion(mult = 0)
  ) +
  coord_cartesian(xlim = c(0.3, 14.5), ylim = c(0.3, 16.90), clip = "off") +
  labs(
    tag = "B",
    title = "Pairwise bootstrap comparison of associations",
    x = NULL,
    y = NULL
  ) +
  theme_publication +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 6.0, hjust = 1, vjust = 1, margin = margin(t = 2)),
    axis.text.y = element_text(size = 6.7, margin = margin(r = 2)),
    plot.margin = margin(7, 6, 4, 8)
  )

# Panel C: prediction rank stability ----------------------------------------
metric_labels <- c(
  delta_C_index = "C_INDEX",
  delta_AUC5 = "AUC5",
  relative_IBS_improvement = "RELATIVE_IBS"
)
# RELATIVE_IBS_DIRECTION_VERIFIED = YES
# The frozen prediction code defines relative IBS improvement as
# (IBS_base - IBS_base_plus_index) / IBS_base, and the frozen ranking code
# ranks the negative of that value; therefore, larger improvement ranks first.
panel_c_data <- prediction_rank |>
  transmute(
    index,
    index_label = factor(index_label, levels = index_levels),
    Metric = factor(unname(metric_labels[metric]), levels = unname(metric_labels)),
    probability = rank_first_probability_attempted
  )

panel_c <- ggplot(panel_c_data, aes(probability, index_label, colour = Metric)) +
  geom_point(position = position_dodge(width = 0.52), size = 1.60) +
  scale_x_continuous(
    limits = c(0, 0.55), breaks = seq(0, 0.50, 0.10),
    labels = label_number(scale = 100, accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = c(0.35, 0.35))) +
  scale_colour_manual(values = c(
    C_INDEX = blue,
    AUC5 = orange,
    RELATIVE_IBS = teal
  ), labels = c(
    C_INDEX = expression(Delta ~ "Harrell C-index"),
    AUC5 = expression(Delta ~ "5-year time-dependent AUC"),
    RELATIVE_IBS = "Relative IBS improvement"
  )) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(
    tag = "C",
    title = "Resampling stability of predictive ranking",
    x = "Probability of ranking first (%)",
    y = NULL
  ) +
  theme_publication +
  theme(
    axis.text.y = element_text(size = 6.7, margin = margin(r = 2)),
    legend.text = element_text(size = 6.0)
  )

# Panel D: calibration slopes in two outcome blocks -------------------------
calibration_indices <- c("Base", "mAHEI2010", "uPDI", "PHDI", "NOVA-UPF", "FII")
calibration_labels <- c(
  Base = "Base model", mAHEI2010 = "modified AHEI-2010", uPDI = "uPDI",
  PHDI = "PHDI", `NOVA-UPF` = "NOVA-UPF", FII = "FII"
)
calibration_y <- c(
  all_death = setNames(13:8, calibration_indices),
  cvd_death = setNames(6:1, calibration_indices)
)
panel_d_data <- calibration |>
  filter(index %in% calibration_indices, outcome %in% c("all_death", "cvd_death")) |>
  mutate(
    Outcome = recode(outcome, all_death = "All-cause mortality", cvd_death = "Cardiovascular mortality"),
    Model = if_else(index == "Base", "Base model", "Base + index"),
    Legend_key = factor(
      paste(Outcome, Model, sep = "|"),
      levels = c(
        "All-cause mortality|Base + index",
        "All-cause mortality|Base model",
        "Cardiovascular mortality|Base + index",
        "Cardiovascular mortality|Base model"
      )
    ),
    y = if_else(outcome == "all_death", unname(calibration_y[paste0("all_death.", index)]),
                unname(calibration_y[paste0("cvd_death.", index)]))
  )
stopifnot(nrow(panel_d_data) == 12L, all(is.finite(panel_d_data$y)))

y_breaks <- c(13:8, 6:1)
y_labels <- rep(unname(calibration_labels[calibration_indices]), 2)

panel_d <- ggplot(panel_d_data, aes(point_slope, y, colour = Legend_key, shape = Legend_key)) +
  geom_vline(xintercept = 1, colour = grey, linewidth = 0.34, linetype = 2) +
  geom_errorbar(aes(xmin = slope_lower, xmax = slope_upper), orientation = "y", width = 0.13, linewidth = 0.40) +
  geom_point(size = 1.65, fill = "white", stroke = 0.42) +
  annotate("text", x = 0.802, y = 14.15, label = "All-cause mortality", hjust = 0,
           family = "Helvetica", fontface = "bold", size = 2.38, colour = dark) +
  annotate("text", x = 0.802, y = 7.15, label = "Cardiovascular mortality", hjust = 0,
           family = "Helvetica", fontface = "bold", size = 2.38, colour = dark) +
  scale_x_continuous(
    breaks = c(0.80, 0.85, 0.90, 0.95, 1.00),
    labels = label_number(accuracy = 0.01),
    expand = expansion(mult = c(0.015, 0.015))
  ) +
  scale_y_continuous(limits = c(0.45, 14.55), breaks = y_breaks, labels = y_labels, expand = expansion(mult = 0)) +
  scale_colour_manual(
    values = c(
      `All-cause mortality|Base + index` = blue,
      `All-cause mortality|Base model` = blue,
      `Cardiovascular mortality|Base + index` = orange,
      `Cardiovascular mortality|Base model` = orange
    ),
    labels = c(
      `All-cause mortality|Base + index` = "All-cause: Base + index",
      `All-cause mortality|Base model` = "All-cause: Base model",
      `Cardiovascular mortality|Base + index` = "Cardiovascular: Base + index",
      `Cardiovascular mortality|Base model` = "Cardiovascular: Base model"
    )
  ) +
  scale_shape_manual(
    values = c(
      `All-cause mortality|Base + index` = 21,
      `All-cause mortality|Base model` = 15,
      `Cardiovascular mortality|Base + index` = 21,
      `Cardiovascular mortality|Base model` = 15
    ),
    labels = c(
      `All-cause mortality|Base + index` = "All-cause: Base + index",
      `All-cause mortality|Base model` = "All-cause: Base model",
      `Cardiovascular mortality|Base + index` = "Cardiovascular: Base + index",
      `Cardiovascular mortality|Base model` = "Cardiovascular: Base model"
    )
  ) +
  coord_cartesian(xlim = c(0.76, 1.03), clip = "off") +
  guides(
    colour = guide_legend(nrow = 2, byrow = TRUE),
    shape = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  labs(
    tag = "D",
    title = "Calibration slopes",
    x = "Calibration slope",
    y = NULL
  ) +
  theme_publication +
  theme(
    axis.text.y = element_text(size = 6.5, margin = margin(r = 2)),
    legend.text = element_text(size = 6.0),
    legend.key.width = unit(7, "pt"),
    legend.spacing.x = unit(2, "pt")
  )

panel_a_legend <- cowplot::get_legend(
  panel_a + theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.box.margin = margin(0, 0, 0, 0),
    legend.margin = margin(0, 0, 0, 0)
  )
)
panel_a_legend_centered <- cowplot::ggdraw() +
  cowplot::draw_grob(
    panel_a_legend,
    # Centre the compact legend beneath the full Panel A footprint. The
    # plotting region is shifted right by the shared index labels, so the
    # legend viewport follows the same optical centre.
    x = 0.57, y = 0.5, width = 0.64, height = 1,
    hjust = 0.5, vjust = 0.5
  )
panel_a_core <- panel_a + theme(legend.position = "none", plot.margin = margin(7, 5, 0, 3.5))
panel_a_stack <- panel_a_core / patchwork::wrap_elements(full = panel_a_legend_centered) +
  plot_layout(heights = c(1, 0.060))
panel_a_for_layout <- patchwork::wrap_elements(full = panel_a_stack)

figure <- panel_a_for_layout + panel_b + panel_c + panel_d +
  plot_layout(ncol = 2, widths = c(0.92, 1.08), heights = c(1, 1))

qa_base <- file.path(qa_dir, stem)
require_patchwork_panel_alignment(
  figure,
  manifest_path = paste0(qa_base, ".alignment-layout.json"),
  report_path = paste0(qa_base, ".alignment.json"),
  overlay_svg = paste0(qa_base, ".alignment.svg"),
  width_in = width_in,
  height_in = height_in,
  panel_ids = c("A", "B", "C", "D"),
  row_groups = list(c("A", "B"), c("C", "D")),
  column_groups = list(c("A", "C"), c("B", "D")),
  audit_script = Sys.getenv("AUTHOR_EXTERNAL_0C4681D33A"),
  python = "/usr/bin/python3",
  strict = TRUE
)

svglite::svglite(paste0(qa_base, ".svg"), width = width_in, height = height_in)
print(figure)
grDevices::dev.off()

pdf_path <- file.path(output_dir, paste0(stem, ".pdf"))
if (identical(Sys.info()[["sysname"]], "Darwin")) {
  grDevices::quartz(file = pdf_path, type = "pdf", width = width_in, height = height_in, family = "Helvetica")
} else {
  grDevices::cairo_pdf(filename = pdf_path, width = width_in, height = height_in, family = "Helvetica")
}
print(figure)
grDevices::dev.off()

ragg::agg_tiff(
  file.path(output_dir, paste0(stem, ".tiff")),
  width = width_in, height = height_in, units = "in", res = 600,
  compression = "lzw", background = "white"
)
print(figure)
grDevices::dev.off()

ragg::agg_png(
  paste0(qa_base, ".png"),
  width = width_in, height = height_in, units = "in", res = 300,
  background = "white"
)
print(figure)
grDevices::dev.off()

cat("Main Figure 2 publication candidate exported from frozen summaries; statistics recalculated = NO.\n")
