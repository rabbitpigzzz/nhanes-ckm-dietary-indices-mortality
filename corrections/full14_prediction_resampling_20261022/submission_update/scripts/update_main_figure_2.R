suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(patchwork)
  library(svglite)
  library(ragg)
})

source("analysis/full14_resampling/00_common.R")
source("analysis/manuscript/panel_alignment_fixed.R")

output_dir <- "corrections/full14_prediction_resampling_20261022/submission_update/working"
qa_dir <- "corrections/full14_prediction_resampling_20261022/submission_update/qa"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

stem <- "Main_Figure_2"
width_mm <- 183
height_mm <- 117
blue <- "#0072B2"
orange <- "#D55E00"
dark <- "#252525"
hr_colour <- "#333333"
grey <- "#7A7A7A"

association_path <- file.path(formal_dir, "FULL14_ASSOCIATION_POINT_ESTIMATES.csv")
prediction_path <- "corrections/full14_prediction_resampling_20261022/results/FULL14_ALLCAUSE_PREDICTION_RESAMPLING_CORRECTED.csv"

association <- read.csv(association_path, check.names = FALSE) |>
  filter(outcome_variable == "all_death", model == "B")
prediction <- read.csv(prediction_path, check.names = FALSE) |>
  filter(metric %in% c("delta_C_index", "delta_AUC5"))

expected_indices <- full14
expected_labels <- unname(full14_label[expected_indices])
stopifnot(
  nrow(association) == 14L,
  setequal(association$index, expected_indices),
  all(is.finite(association$HR)),
  all(is.finite(association$CI_low)),
  all(is.finite(association$CI_high)),
  all(association$CI_low > 0),
  all(association$CI_low <= association$HR),
  all(association$HR <= association$CI_high),
  nrow(prediction) == 28L,
  all(table(prediction$metric) == 14L),
  all(vapply(split(prediction$index, prediction$metric), setequal, logical(1), expected_indices)),
  all(is.finite(prediction$point_estimate)),
  all(is.finite(prediction$lower)),
  all(is.finite(prediction$upper)),
  all(prediction$lower <= prediction$point_estimate),
  all(prediction$point_estimate <= prediction$upper)
)

# The order is frozen to the formal FULL14 registry and shared by both panels.
shared_levels <- rev(expected_labels)
association$index_label <- factor(association$index_label, levels = shared_levels)
prediction$index_label <- factor(prediction$index_label, levels = shared_levels)
prediction$Metric <- factor(
  recode(prediction$metric, delta_C_index = "C_INDEX", delta_AUC5 = "AUC5"),
  levels = c("C_INDEX", "AUC5")
)

publication_theme <- theme_classic(base_size = 7.8, base_family = "Helvetica") +
  theme(
    axis.line = element_line(linewidth = 0.35, colour = dark),
    axis.ticks = element_line(linewidth = 0.35, colour = dark),
    axis.text = element_text(size = 7.6, colour = dark),
    axis.title = element_text(size = 7.8, colour = dark),
    axis.title.x = element_text(margin = margin(t = 5)),
    plot.title = element_text(size = 8.8, face = "bold", colour = dark, hjust = 0.5),
    plot.title.position = "panel",
    plot.tag = element_text(size = 9.5, face = "bold", colour = dark, hjust = 0, vjust = 1),
    plot.tag.position = c(-0.105, 1.045),
    plot.tag.location = "panel",
    plot.margin = margin(8, 5, 3, 7),
    legend.position = "bottom",
    legend.justification = "center",
    legend.title = element_blank(),
    legend.text = element_text(size = 7.6, colour = dark),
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

panel_a <- ggplot(association, aes(HR, index_label)) +
  geom_vline(xintercept = 1, colour = grey, linewidth = 0.38, linetype = 2) +
  geom_errorbar(
    aes(xmin = CI_low, xmax = CI_high),
    orientation = "y", width = 0.14, linewidth = 0.46, colour = hr_colour
  ) +
  geom_point(shape = 16, size = 1.8, colour = hr_colour) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = c(0.45, 0.45))) +
  scale_x_log10(
    breaks = c(0.8, 0.9, 1.0, 1.1, 1.2),
    labels = number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  coord_cartesian(xlim = c(0.8, 1.2), clip = "off") +
  labs(
    tag = "A",
    title = "Association with all-cause mortality",
    x = "Hazard ratio per 1-SD increment",
    y = NULL
  ) +
  publication_theme +
  theme(axis.text.y = element_text(size = 7.8, colour = dark, margin = margin(r = 3)))

dodge <- position_dodge(width = 0.38, reverse = TRUE)
panel_b <- ggplot(prediction, aes(point_estimate, index_label, colour = Metric)) +
  geom_vline(xintercept = 0, colour = grey, linewidth = 0.38) +
  geom_vline(xintercept = 0.003, colour = "#A8A8A8", linewidth = 0.34, linetype = 3) +
  geom_vline(xintercept = 0.005, colour = "#A8A8A8", linewidth = 0.34, linetype = 3) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper),
    orientation = "y", position = dodge, width = 0.11, linewidth = 0.44
  ) +
  geom_point(position = dodge, shape = 16, size = 1.75) +
  scale_y_discrete(drop = FALSE, expand = expansion(add = c(0.45, 0.45))) +
  scale_x_continuous(
    breaks = c(-0.006, -0.003, 0, 0.003, 0.006),
    labels = label_number(accuracy = 0.001),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_colour_manual(
    values = c("C_INDEX" = blue, "AUC5" = orange),
    labels = c(
      expression(Delta~"Harrell C-index"),
      expression(Delta~"5-year time-dependent AUC")
    )
  ) +
  coord_cartesian(xlim = c(-0.0062, 0.0085), clip = "off") +
  labs(
    tag = "B",
    title = "Incremental discrimination",
    x = "Change in discrimination after adding each index",
    y = NULL
  ) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE, override.aes = list(linewidth = 0.55))) +
  publication_theme +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )

hr_key <- ggplot() +
  annotate(
    "segment", x = 0.30, xend = 0.37, y = 0.5, yend = 0.5,
    colour = hr_colour, linewidth = 0.46
  ) +
  annotate("point", x = 0.335, y = 0.5, colour = hr_colour, size = 1.8) +
  annotate(
    "text", x = 0.40, y = 0.5, label = "Adjusted HR (95% CI)",
    hjust = 0, vjust = 0.5, family = "Helvetica", size = 2.68,
    colour = dark
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(0, 0, 0, 0))

figure <- panel_a + panel_b + hr_key + guide_area() +
  plot_layout(
    design = "
AB
CD
",
    widths = c(1.08, 1),
    heights = c(1, 0.055),
    guides = "collect"
  ) &
  theme(legend.position = "bottom")

width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
qa_base <- file.path(qa_dir, stem)
require_patchwork_panel_alignment(
  figure,
  manifest_path = paste0(qa_base, ".alignment-layout.json"),
  report_path = paste0(qa_base, ".alignment.json"),
  overlay_svg = paste0(qa_base, ".alignment.svg"),
  width_in = width_in,
  height_in = height_in,
  panel_ids = c("A", "B", "HR_KEY", "GUIDE_AREA"),
  row_groups = list(c("A", "B")),
  audit_script = Sys.getenv("AUTHOR_EXTERNAL_0C4681D33A"),
  python = "/usr/bin/python3",
  strict = TRUE
)

svglite::svglite(paste0(qa_base, ".svg"), width = width_in, height = height_in)
print(figure)
grDevices::dev.off()

# Quartz embeds a Helvetica subset on macOS while preserving selectable vector
# text. Cairo is the editable-text fallback for non-macOS reproductions.
pdf_path <- file.path(output_dir, paste0(stem, ".pdf"))
if (identical(Sys.info()[["sysname"]], "Darwin")) {
  grDevices::quartz(
    file = pdf_path, type = "pdf", width = width_in, height = height_in,
    family = "Helvetica"
  )
} else {
  grDevices::cairo_pdf(
    filename = pdf_path, width = width_in, height = height_in,
    family = "Helvetica"
  )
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

cat("Final Main Figure 2 exported from frozen point-estimate and bootstrap-summary files; statistics recalculated = NO.\n")
