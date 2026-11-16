#----------------------------------------------------------#
#-figure_sensitivity_parameters.R--------------------------#
#----------------------------------------------------------#
#
# Figure of the sensitivity analysis of the parameters that generate
# the chemically mediated plant-herbivore networks.
#
# Each column shows one parameter, varied alone while the others keep
# the values of the main analyses. The figure has three rows:
#
#   a. Preference of herbivores for crops along the compound richness
#      of non-crop plants, when non-crop plants produce no
#      crop-associated compounds.
#
#   b. Crop self-reinforcement along the same gradient.
#
#   c. Preference of herbivores for crops when non-crop plants of
#      intermediate compound richness produce none (no overlap) or all
#      (full overlap) of the crop-associated compounds.
#
# Input  : outputs/sensitivity_parameters.rds
# Output : figures/sensitivity_parameters.pdf
#          figures/sensitivity_parameters.png

library(here)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("figures"), showWarnings=FALSE, recursive=TRUE)

sensitivity_file <- here("outputs", "sensitivity_parameters.rds")

if (!file.exists(sensitivity_file))
  stop("outputs/sensitivity_parameters.rds was not found. ",
       "Run scripts/sensitivity_parameters.R first.")

sensitivity_summary <- readRDS(sensitivity_file)

# Parameters in the order of the columns of the figure
parameter_labels <- c(
  p_attract          = "Attraction of specialists\nto their focal crop",
  p_repel            = "Repulsion of specialists\nby other crops",
  p_gen_respond      = "Responses to\ngeneralist compounds",
  p_gen_crop         = "Compound richness\nof crops",
  herbivore_scenario = "Herbivore\nassemblage"
)

# Plain names for the herbivore assemblages
assemblage_labels <- c(
  specialists_only = "Specialists only",
  mixed            = "Mixed",
  generalist_only  = "Generalists only"
)

# The value of the main analyses is the focal series (black). The lower
# and the higher values of each parameter contrast in blue and vermillion.
pal_level <- c(lower="#0072B2", default="black", higher="#D55E00")

# Generalist compounds per non-crop plant under intermediate richness
k_intermediate <- 4L

# x-axes of the figure. Rows a and b follow the compound richness of
# non-crop plants. Row c follows chemical overlap, from non-crop plants
# that produce no crop-associated compounds to non-crop plants that
# produce all of them.
axis_richness <- list(
  variable = "k",
  breaks   = seq(0, 6, 2),
  labels   = seq(0, 6, 2),
  title    = "Generalist compounds\nper non-crop plant",
  expand   = 0.05
)

axis_overlap <- list(
  variable = "n_cross",
  breaks   = c(0, 3),
  labels   = c("None", "All"),
  title    = "Crop-associated compounds\nper non-crop plant",
  expand   = 0.3
)

base_text_size <- 12


#-----------------------------#
#-Plot data-------------------#
#-----------------------------#

sensitivity_summary <- sensitivity_summary |>
  mutate(
    level = factor(level, levels=names(pal_level)),
    value_label = ifelse(
      parameter == "herbivore_scenario",
      assemblage_labels[value],
      value
    )
  )

# Rows a and b follow the gradient of compound richness of non-crop
# plants without chemical overlap.
richness_data <- sensitivity_summary |>
  filter(n_cross == 0L)

# Row c compares no chemical overlap with full chemical overlap under
# intermediate compound richness.
overlap_data <- sensitivity_summary |>
  filter(k == k_intermediate)


#-----------------------------#
#-Panel factory---------------#
#-----------------------------#

# Draw one panel: the three values of one parameter along the x-axis
# of its row.
#
# Arguments:
#   plot_data    - richness_data or overlap_data
#   variable     - column to plot on the y-axis
#   parameter_id - parameter shown in this panel
#   x_axis       - axis_richness or axis_overlap
#   y_limits     - y-axis limits, shared by the panels of a row
#   y_label      - y-axis title, or NULL to hide the y-axis title and text
#   guide        - optional y value of a dotted reference line
#   show_title   - whether to draw the parameter name above the panel
#   show_values  - whether to label the three values inside the panel
#   show_xlab    - whether to draw the x-axis title
#   tag          - optional panel tag
plot_sensitivity_panel <- function(plot_data, variable, parameter_id,
                                   x_axis, y_limits, y_label=NULL,
                                   guide=NULL, show_title=FALSE,
                                   show_values=FALSE, show_xlab=FALSE,
                                   tag=NULL) {

  panel_data <- plot_data |>
    filter(parameter == parameter_id)

  p <- ggplot(panel_data)

  if (!is.null(guide))
    p <- p + geom_hline(yintercept=guide, linetype="dotted",
                        color="grey40", linewidth=0.4)

  p <- p +
    geom_line(aes(x=.data[[x_axis$variable]], y=.data[[variable]],
                  color=level),
              linewidth=0.9) +
    geom_point(aes(x=.data[[x_axis$variable]], y=.data[[variable]],
                   fill=level),
               shape=21, color="black", size=2) +
    scale_color_manual(values=pal_level) +
    scale_fill_manual(values=pal_level) +
    scale_x_continuous(breaks=x_axis$breaks, labels=x_axis$labels,
                       expand=expansion(mult=x_axis$expand)) +
    coord_cartesian(ylim=y_limits) +
    xlab(x_axis$title) +
    ylab(y_label) +
    theme_pubr(base_size=base_text_size) +
    theme(
      legend.position="none",
      plot.title=element_text(size=base_text_size, face="bold", hjust=0.5,
                              lineheight=0.95),
      plot.tag=element_text(face="bold", size=18),
      plot.margin=margin(6, 8, 6, 8)
    )

  # The values of the parameter are labelled inside the panel, in the
  # colour of their line, above the middle of the x-axis.
  if (show_values) {

    value_labels <- panel_data |>
      distinct(level, value_label) |>
      arrange(level)

    y_span <- diff(y_limits)

    p <- p + annotate(
      "text",
      x=mean(range(x_axis$breaks)),
      y=y_limits[2] - (seq_len(nrow(value_labels)) - 0.5) * 0.085 * y_span,
      label=value_labels$value_label,
      color=pal_level[as.character(value_labels$level)],
      size=3.6
    )
  }

  if (show_title) p <- p + ggtitle(parameter_labels[[parameter_id]])
  if (!show_xlab) p <- p + theme(axis.title.x=element_blank())
  if (is.null(y_label)) p <- p + theme(axis.text.y=element_blank())
  if (!is.null(tag)) p <- p + labs(tag=tag)

  return(p)
}


#-----------------------------#
#-Panels----------------------#
#-----------------------------#

parameter_ids <- names(parameter_labels)

# Each row shares its y-axis limits so that the columns are comparable.
# Row a leaves room at the top for the labels of the values.
limits_preference    <- c(0.49, 0.61)
limits_reinforcement <- c(1.6, 2.7)
limits_overlap       <- c(0.49, 0.65)

# Row a: preference of herbivores for crops along compound richness
row_preference <- lapply(seq_along(parameter_ids), function(i) {
  plot_sensitivity_panel(
    plot_data=richness_data,
    variable="crop_preference_mean",
    parameter_id=parameter_ids[i],
    x_axis=axis_richness,
    y_limits=limits_preference,
    y_label=if (i == 1) "Herbivore preference\nfor crops" else NULL,
    guide=0.5,
    show_title=TRUE,
    show_values=TRUE,
    tag=if (i == 1) "a" else NULL
  )
})

# Row b: crop self-reinforcement along compound richness
row_reinforcement <- lapply(seq_along(parameter_ids), function(i) {
  plot_sensitivity_panel(
    plot_data=richness_data,
    variable="self_reinforcement_mean",
    parameter_id=parameter_ids[i],
    x_axis=axis_richness,
    y_limits=limits_reinforcement,
    y_label=if (i == 1) "Crop\nself-reinforcement" else NULL,
    show_xlab=TRUE,
    tag=if (i == 1) "b" else NULL
  )
})

# Row c: preference of herbivores for crops with and without chemical
# overlap
row_overlap <- lapply(seq_along(parameter_ids), function(i) {
  plot_sensitivity_panel(
    plot_data=overlap_data,
    variable="crop_preference_mean",
    parameter_id=parameter_ids[i],
    x_axis=axis_overlap,
    y_limits=limits_overlap,
    y_label=if (i == 1) "Herbivore preference\nfor crops" else NULL,
    guide=0.5,
    show_xlab=TRUE,
    tag=if (i == 1) "c" else NULL
  )
})


#-----------------------------#
#-Building and saving figure--#
#-----------------------------#

fig <- wrap_plots(
  c(row_preference, row_reinforcement, row_overlap),
  ncol=length(parameter_ids)
)

ggsave(
  filename=here("figures", "sensitivity_parameters.pdf"),
  plot=fig,
  width=13,
  height=9.2,
  device=cairo_pdf
)

ggsave(
  filename=here("figures", "sensitivity_parameters.png"),
  plot=fig,
  width=13,
  height=9.2,
  dpi=300
)

cat("Figure saved to figures/sensitivity_parameters.pdf\n")
