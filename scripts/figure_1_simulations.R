#----------------------------------------------------------#
#-figure_1_simulations.R-----------------------------------#
#----------------------------------------------------------#
#
# Figure 1. Compare crop and non-crop herbivore pressure across the
# focal mixed-herbivore chemistry scenarios and the structured spatial
# arrangements used in the manuscript.
#
# Relative herbivore pressure is scaled to the neutral movement
# expectation for the same grid and arrangement. A value of 1 means
# pressure matches what local movement predicts when herbivores are
# insensitive to plant chemistry.
#
# Input  : outputs/spatial_simulations/visit_summary.rds
# Output : figures/figure_1_simulations.pdf
#          figures/figure_1_simulations.png

library(here)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)

source(here("src", "project_settings.R"))
source(here("src", "project_labels.R"))
source(here("src", "create_landscape.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("figures"), showWarnings=FALSE, recursive=TRUE)

visit_summary <- readRDS(
  here("outputs", "spatial_simulations", "visit_summary.rds")
)

# These focal contrasts define the left-to-right narrative on the
# x-axis: crop-associated compounds first, then the phytochemical
# richness contrast within high and no crop-non-crop chemical overlap.
# Here n_cross is the number of crop-associated compounds carried by
# non-crop plants.
focal_scenarios <- data.frame(
  scenario_id = c(
    "crop_specific_full_overlap",
    "intermediate_richness_high_overlap",
    "intermediate_richness_no_overlap",
    "high_richness_high_overlap",
    "high_richness_no_overlap"
  ),
  k = c(0L, 4L, 4L, 6L, 6L),
  n_cross = c(3L, 3L, 0L, 3L, 0L),
  scenario_label = c(
    "Crop-associated\ncompounds only",
    "Intermediate\nrichness\nFull overlap",
    "Intermediate\nrichness\nNo overlap",
    "High\nrichness\nFull overlap",
    "High\nrichness\nNo overlap"
  ),
  stringsAsFactors=FALSE
)

arrangement_labels <- c(
  diversified_border_random =
    "Diversified border\n(random)",
  diversified_border =
    "Diversified border\n(crop blocks)",
  blocks_diversified_streets =
    "Crop blocks with\ndiversified alleys",
  intercrop_diversified_border =
    "Intercrop with\ndiversified border",
  intercrop_diversified_streets =
    "Intercrop with\ndiversified alleys",
  intercrop_push_pull_diversified_streets =
    "Intercrop border +\ndiversified alleys"
)

arrangement_levels <- unname(arrangement_labels)

category_labels <- plant_category_labels
plant_cols      <- plant_category_palette
plant_palette   <- plant_species_palette

axis_title_size <- 16
axis_text_size <- 14
scenario_text_size <- 12.5


#-----------------------------#
#-Herbivore-pressure summary--#
#-----------------------------#

required_columns <- c(
  "relative_visit_crop_mean",
  "relative_visit_crop_se",
  "relative_visit_noncrop_mean",
  "relative_visit_noncrop_se"
)

if (!all(required_columns %in% names(visit_summary)))
  stop("visit_summary.rds is missing neutral-relative herbivore-pressure columns. ",
       "Run scripts/postprocess_spatial_simulations.R first.")

visit_focal <- visit_summary |>
  filter(herbivore_scenario == "mixed") |>
  inner_join(focal_scenarios, by=c("k", "n_cross")) |>
  filter(arrangement %in% names(arrangement_labels)) |>
  mutate(
    scenario_label = factor(
      scenario_label,
      levels=focal_scenarios$scenario_label
    ),
    arrangement = factor(
      arrangement_labels[arrangement],
      levels=arrangement_levels
    )
  )

if (length(unique(visit_focal$scenario_label)) != nrow(focal_scenarios))
  stop("Not all focal chemistry scenarios were found in visit_summary.rds.")

# The standard errors use the network replicate as the unit of
# replication. They are computed across networks, after each network is
# averaged across its herbivores and landscape replicates.
visit_plot_data <- bind_rows(
  visit_focal |>
    transmute(
      scenario_label,
      arrangement,
      plant_category = "crop",
      mean = relative_visit_crop_mean,
      se = relative_visit_crop_se
    ),
  visit_focal |>
    transmute(
      scenario_label,
      arrangement,
      plant_category = "non-crop",
      mean = relative_visit_noncrop_mean,
      se = relative_visit_noncrop_se
    )
) |>
  mutate(
    scenario_x = as.numeric(scenario_label),
    plant_category = factor(
      category_labels[plant_category],
      levels=c("Crop", "Non-crop")
    )
  )


#-----------------------------#
#-Spatial layout insets-------#
#-----------------------------#

set.seed(42)

layout_inset_data <- lapply(names(arrangement_labels), function(arrangement) {

  landscape <- generate_landscape(
    N_landscapes = 1L,
    proportions  = plant_proportions,
    L            = landscape_size,
    arrangement  = arrangement,
    border_width = 2L
  )[[1]]

  data.frame(
    arrangement = unname(arrangement_labels[arrangement]),
    row = as.vector(row(landscape)),
    col = as.vector(col(landscape)),
    plant_id = as.vector(landscape),
    stringsAsFactors=FALSE
  )
})

layout_inset_data <- bind_rows(layout_inset_data) |>
  mutate(
    arrangement = factor(arrangement, levels=arrangement_levels),
    plant = factor(
      plant_labels[names(plant_proportions)[plant_id]],
      levels=plant_labels
    )
  )

plot_layout_inset <- function(arrangement_name) {

  inset_data <- layout_inset_data |>
    filter(arrangement == arrangement_name)

  p <- ggplot(inset_data, aes(x=col, y=row, fill=plant)) +
    geom_raster(interpolate=FALSE) +
    coord_equal(expand=FALSE) +
    scale_y_reverse() +
    scale_fill_manual(values=plant_palette, guide="none") +
    theme_void() +
    theme(plot.margin=margin(0, 0, 0, 0))

  return(p)
}


#-----------------------------#
#-Figure 1--------------------#
#-----------------------------#

scenario_breaks <- seq_len(nrow(focal_scenarios))

visit_y_min <- min(visit_plot_data$mean - visit_plot_data$se, 1, na.rm=TRUE)
visit_y_max <- max(visit_plot_data$mean + visit_plot_data$se, 1, na.rm=TRUE)
visit_y_span <- max(visit_y_max - visit_y_min, 0.1)

visit_y_lower <- max(0, visit_y_min - 0.08 * visit_y_span)
visit_y_upper <- visit_y_max + 0.85 * visit_y_span
arrangement_label_y <- visit_y_upper - 0.08 * visit_y_span

plot_visit_panel <- function(arrangement_name,
                             show_y_text=TRUE,
                             show_x_text=TRUE) {

  panel_data <- visit_plot_data |>
    filter(arrangement == arrangement_name)

  p <- ggplot(
    panel_data,
    aes(x=scenario_x, y=mean, color=plant_category, group=plant_category)
  ) +
    annotate(
      "text",
      x=0.72,
      y=arrangement_label_y,
      label=as.character(arrangement_name),
      hjust=0,
      vjust=1,
      fontface="bold",
      size=4.1,
      lineheight=0.95
    ) +
    geom_hline(yintercept=1, linetype="dashed", linewidth=0.35,
               color="grey55") +
    geom_errorbar(aes(ymin=mean - se, ymax=mean + se),
                  width=0.12, linewidth=0.45,
                  position=position_dodge(width=0.25)) +
    geom_point(size=3.1, position=position_dodge(width=0.25)) +
    scale_x_continuous(
      breaks=scenario_breaks,
      labels=focal_scenarios$scenario_label,
      limits=c(0.65, length(scenario_breaks) + 0.35),
      expand=expansion(mult=c(0, 0))
    ) +
    scale_y_continuous(breaks=seq(0.75, 1.5, 0.25)) +
    scale_color_manual(values=plant_cols, name=NULL) +
    coord_cartesian(ylim=c(visit_y_lower, visit_y_upper), clip="off") +
    xlab(NULL) +
    ylab(NULL) +
    theme_pubr(base_size=16) +
    theme(
      legend.position="top",
      legend.text=element_text(size=14),
      axis.title=element_text(size=axis_title_size),
      axis.text.x=if (show_x_text) {
        element_text(size=scenario_text_size, angle=35, hjust=1,
                     vjust=1, lineheight=0.9)
      } else {
        element_blank()
      },
      axis.ticks.x=if (show_x_text) element_line() else element_blank(),
      axis.text.y=if (show_y_text) {
        element_text(size=axis_text_size)
      } else {
        element_blank()
      },
      axis.ticks.y=if (show_y_text) element_line() else element_blank(),
      axis.line.x=if (show_x_text) element_line() else element_blank(),
      axis.line.y=if (show_y_text) element_line() else element_blank(),
      panel.grid.minor=element_blank(),
      plot.margin=margin(8, 10, 8, 18)
    )

  p <- p + inset_element(
    plot_layout_inset(arrangement_name),
    left=0.335,
    bottom=0.585,
    right=0.745,
    top=1.015,
    align_to="panel",
    clip=FALSE
  )

  return(p)
}

panel_plots <- lapply(seq_along(arrangement_levels), function(i) {
  plot_visit_panel(
    arrangement_name=arrangement_levels[i],
    show_y_text=i %% 2 == 1,
    show_x_text=i > 4
  )
})

fig_panels <- wrap_plots(panel_plots, ncol=2, guides="collect") &
  theme(legend.position="top")

# The y-axis title is shared by all panels, so it is drawn once beside
# them, at the height of the middle row.
y_axis_title <- wrap_elements(full=grid::textGrob(
  "Relative herbivore pressure",
  y=grid::unit(0.55, "npc"),
  rot=90,
  gp=grid::gpar(fontsize=axis_title_size)
))

# The x-axis title is also shared by all panels, so it is drawn once
# below them, centred on the plotting area of the two columns.
x_axis_title <- wrap_elements(full=grid::textGrob(
  "Phytochemical diversity scenario",
  x=grid::unit(0.53, "npc"),
  gp=grid::gpar(fontsize=axis_title_size)
))

fig <- wrap_plots(
  y_axis_title, fig_panels,
  plot_spacer(), x_axis_title,
  ncol=2,
  widths=c(0.035, 1),
  heights=c(1, 0.035)
)

ggsave(
  filename=here("figures", "figure_1_simulations.pdf"),
  plot=fig,
  width=10.5,
  height=9.4,
  device=cairo_pdf
)

ggsave(
  filename=here("figures", "figure_1_simulations.png"),
  plot=fig,
  width=10.5,
  height=9.4,
  dpi=600
)

cat("Figure 1 saved to figures/figure_1_simulations.pdf\n")
