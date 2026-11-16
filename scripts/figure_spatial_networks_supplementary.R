#----------------------------------------------------------#
#-figure_spatial_networks_supplementary.R------------------#
#----------------------------------------------------------#
#
# Build the supplementary figure that complements Figure 3. Figure 3
# represents the analytical partitioning as plant-level networks for
# four spatial arrangements. This script builds the same figure for the
# two remaining arrangements, the diversified border with random crop
# placement and the intercrop border with diversified alleys. The
# analysis and the panels follow scripts/figure_3_spatial_networks.R.
# The figure has three layers:
#
#   a. The symmetrized relative spatial exposure network, G / V0_p,
#      drawn over a translucent example landscape for each spatial
#      arrangement.
#
#   b. The same relative spatial exposure network, with edge colour
#      given by the plant-plant indirect-effect component, M* - 1. Wide
#      coloured edges are therefore the effects most likely to be
#      expressed in space.
#
#   c. The resulting contributions of neighboring plant species to
#      herbivore pressure on crops, normalized by neutral crop pressure.
#
# Input  : outputs/spatial_simulations/network_sets/*.rds
#          outputs/figure_3_spatial_networks.rds (scales of Figure 3)
#          src/create_landscape.R
#          src/neutral_movement_baseline.R
#          src/analytical_spatial_predictions.R
# Output : outputs/spatial_networks_supplementary.rds
#          figures/spatial_networks_supplementary.pdf
#          figures/spatial_networks_supplementary.png

library(here)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(dplyr)

source(here("src", "project_settings.R"))
source(here("src", "project_labels.R"))
source(here("src", "load_network_bundle.R"))
source(here("src", "create_landscape.R"))
source(here("src", "grid_neighbourhoods.R"))
source(here("src", "neutral_movement_baseline.R"))
source(here("src", "analytical_spatial_predictions.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("figures"), showWarnings=FALSE, recursive=TRUE)
dir.create(here("outputs"), showWarnings=FALSE, recursive=TRUE)

set.seed(42)

L            <- landscape_size
N_landscapes <- 30L

# Panels a and b show the spatial filtering of one focal chemical
# scenario. Panel c then adds the crop-associated-only scenario as a
# reference contrast for the realized contribution to crops.
network_scenario_id <- "intermediate_richness_no_overlap"

panel_c_scenario_ids <- c(
  "intermediate_richness_no_overlap",
  "crop_specific_full_overlap"
)

panel_c_scenario_labels <- c(
  intermediate_richness_no_overlap =
    "Intermediate richness with no overlap",
  crop_specific_full_overlap =
    "Crop-associated compounds only"
)

panel_c_scenarios <- select_chemistry_scenarios(
  panel_c_scenario_ids
) |>
  mutate(
    scenario_label = unname(panel_c_scenario_labels[scenario_id])
  )

network_scenario <- panel_c_scenarios |>
  filter(.data$scenario_id == .env$network_scenario_id)

# The two spatial arrangements that are not shown in Figure 3
arrangements <- c(
  "diversified_border_random",
  "intercrop_push_pull_diversified_streets"
)

arrangement_labels <- c(
  diversified_border_random =
    "Diversified border\n(random)",
  intercrop_push_pull_diversified_streets =
    "Intercrop border +\ndiversified alleys"
)

plant_axis_levels <- unname(plant_labels)

crop_ids    <- which(plant_roles == "crop")
noncrop_ids <- which(plant_roles != "crop")

neutral_cells  <- compute_neutral_cell_visitation(L)
neighbourhoods <- get_local_neighbourhoods(L)

pal_plants <- plant_species_palette
pal_effect <- c(
  negative = "#0047AB",
  positive = "#C0001A"
)

pal_scenarios <- c(
  `Intermediate richness with no overlap` = "#1A1A1A",
  `Crop-associated compounds only` = "#7B3294"
)

axis_title_size <- 16
axis_text_size  <- 14

# Network edge width is based on the row-normalized spatial exposure
# matrix G / V0_p, then symmetrized for drawing as an undirected graph.
# The raw G matrix is still saved in g_matrix_summary.
g_width_legend_label <- "plain(width) == italic(tilde(G))[pq]^0.25"


#-----------------------------#
#-Helper functions------------#
#-----------------------------#

# Average a list of equal-sized matrices without changing their
# dimensions or dimnames. This is used for G, M* - 1, and E summaries.
matrix_mean <- function(matrices) {

  mean_matrix <- Reduce("+", matrices) / length(matrices)

  return(mean_matrix)
}

# Convert a square matrix into an undirected edge table by keeping the
# upper triangle and the diagonal. The diagonal is retained because
# self-exposure is a major part of G in blocked and intercropped
# landscapes.
#
# Arguments:
#   M          - square plant x plant matrix
#   value_name - name assigned to the matrix values
#
# Returns a data frame with one row per undirected edge or self-loop.
matrix_to_undirected_edges <- function(M, value_name) {

  edge_index <- which(upper.tri(M, diag=TRUE), arr.ind=TRUE)

  edge_df <- data.frame(
    from = edge_index[, "row"],
    to   = edge_index[, "col"],
    stringsAsFactors=FALSE
  )

  edge_df[[value_name]] <- M[edge_index]
  edge_df$is_loop <- edge_df$from == edge_df$to

  return(edge_df)
}

# Symmetrize a plant-by-plant matrix for drawing an undirected plant
# network. For G, this means that the edge between p and q shows their
# average mutual spatial exposure. For M* - 1, the matrix is already
# symmetric up to numerical precision, but the same helper keeps the
# plotting data explicit.
#
# Arguments:
#   M - square plant x plant matrix
#
# Returns a symmetric matrix.
symmetrize_matrix <- function(M) {

  M_sym <- (M + t(M)) / 2
  diag(M_sym) <- diag(M)

  return(M_sym)
}

# Normalize each row of G by the neutral pressure of the focal plant,
# V0_p = sum_q G_pq. This converts spatial exposure into the fraction
# of each focal plant's neutral pressure contributed by each neighbor
# species. The resulting matrix is directed, so it is later symmetrized
# only for drawing the undirected network.
#
# Arguments:
#   G - plant x plant spatial exposure matrix
#
# Returns a row-normalized spatial exposure matrix.
normalize_spatial_matrix <- function(G) {

  V0 <- rowSums(G)
  G_relative <- sweep(G, 1, V0, "/")

  return(G_relative)
}

# Convert one example landscape into normalized tile coordinates. These
# tiles draw the spatial arrangement behind panel a while keeping the
# network coordinates on the same 0-1 scale used by panel b.
#
# Arguments:
#   landscape   - L x L matrix of plant IDs
#   arrangement - spatial arrangement label
#
# Returns a data frame with one row per cell.
landscape_to_tiles <- function(landscape, arrangement) {

  L <- nrow(landscape)

  tile_df <- data.frame(
    arrangement = arrangement,
    row = as.vector(row(landscape)),
    col = as.vector(col(landscape)),
    plant_id = as.vector(landscape),
    stringsAsFactors=FALSE
  )

  tile_df$x <- (tile_df$col - 0.5) / L
  tile_df$y <- 1 - ((tile_df$row - 0.5) / L)
  tile_df$tile_width <- 1 / L
  tile_df$plant <- factor(
    plant_axis_levels[tile_df$plant_id],
    levels=plant_axis_levels
  )

  return(tile_df)
}

# Place nodes in the same hexagon-like layout used for the plant
# indirect-effect networks in Figure 2. Keeping the geometry fixed
# across all spatial arrangements makes the contrast among columns come
# from the background and edge weights, not from changes in node layout.
#
# Arguments:
#   landscape   - L x L matrix of plant IDs
#   arrangement - spatial arrangement label
#
# Returns a data frame with x/y coordinates for the six plant nodes.
make_arrangement_node_layout <- function(landscape, arrangement) {

  coords <- data.frame(
    plant_id = seq_len(6),
    x = c(0.26, 0.08, 0.26, 0.74, 0.92, 0.74),
    y = c(0.82, 0.50, 0.18, 0.82, 0.50, 0.18),
    stringsAsFactors=FALSE
  )

  node_df <- coords |>
    mutate(
      plant = plant_axis_levels[plant_id],
      plant_role = plant_roles[plant_id]
    )

  return(node_df)
}

# Join the edge table with the arrangement-specific node coordinates.
# Curvature is deterministic so repeated panels use the same geometry.
#
# Arguments:
#   edge_df - edge table with integer from/to plant IDs
#   node_df - node coordinate table
#
# Returns edge_df with x/y/xend/yend coordinates.
attach_node_coordinates <- function(edge_df, node_df) {

  edge_df <- edge_df |>
    left_join(
      node_df |> select(from=plant_id, x, y),
      by="from"
    ) |>
    left_join(
      node_df |> select(to=plant_id, xend=x, yend=y),
      by="to"
    )

  return(edge_df)
}

# Convert a set of matrix summaries into the plotting data needed for
# the spatial network panels.
#
# Arguments:
#   G           - mean spatial exposure matrix
#   M_minus_one - mean indirect-effect matrix, M* - 1
#   arrangement - spatial arrangement label
#   node_df     - node coordinate table
#
# Returns a data frame with symmetrized G and M* - 1 values.
make_network_edge_data <- function(G, M_minus_one, arrangement, node_df) {

  G_sym <- symmetrize_matrix(G)
  M_sym <- symmetrize_matrix(M_minus_one)

  g_edges <- matrix_to_undirected_edges(G_sym, "G_value")
  m_edges <- matrix_to_undirected_edges(M_sym, "M_minus_one")

  edge_df <- g_edges |>
    select(from, to, G_value, is_loop) |>
    left_join(
      m_edges |> select(from, to, M_minus_one),
      by=c("from", "to")
    ) |>
    mutate(
      arrangement = arrangement,
      arrangement_label = arrangement_labels[arrangement]
    )

  edge_df <- attach_node_coordinates(edge_df, node_df)
  edge_df <- edge_df |>
    filter(G_value > 0)

  return(edge_df)
}

# Convert self-edge rows into circular loop paths around each plant
# node. These paths draw the diagonal of G and M* - 1 with the same
# visual encodings used for ordinary plant-pair edges.
#
# Arguments:
#   loop_edges - edge table rows where from == to
#   radius     - loop radius in normalized network coordinates
#   n_points   - number of points used to draw each loop
#
# Returns a data frame suitable for geom_path().
make_self_loop_paths <- function(loop_edges, radius=0.058,
                                 n_points=90L) {

  if (nrow(loop_edges) == 0L)
    return(data.frame())

  theta <- seq(0, 2 * pi, length.out=n_points)

  loop_paths <- lapply(seq_len(nrow(loop_edges)), function(i) {

    edge_i <- loop_edges[i, ]

    data.frame(
      loop_id = paste(edge_i$arrangement, edge_i$from,
                      edge_i$to, sep="_"),
      arrangement = edge_i$arrangement,
      from = edge_i$from,
      to = edge_i$to,
      G_value = edge_i$G_value,
      G_width = edge_i$G_width,
      M_minus_one = edge_i$M_minus_one,
      x = edge_i$x + radius * cos(theta),
      y = edge_i$y + radius * sin(theta),
      stringsAsFactors=FALSE
    )
  }) |>
    bind_rows()

  return(loop_paths)
}


#-----------------------------#
#-Loading network bundle------#
#-----------------------------#

network_bundles <- load_spatial_network_bundles(
  scenario_table     = panel_c_scenarios,
  herbivore_scenario = "mixed"
)

network_bundle <- network_bundles[[network_scenario_id]]


#-----------------------------#
#-Generating landscapes-------#
#-----------------------------#

# Each arrangement receives a landscape ensemble for the analytical
# summaries. Panel a shows one representative landscape, while G is
# averaged across the full ensemble before being normalized by V0_p.
landscape_sets <- lapply(arrangements, function(arrangement) {
  generate_landscape(
    N_landscapes = N_landscapes,
    proportions  = plant_proportions,
    L            = L,
    arrangement  = arrangement,
    border_width = 2L
  )
})

names(landscape_sets) <- arrangements

example_landscapes <- lapply(landscape_sets, `[[`, 1L)

landscape_tiles <- lapply(arrangements, function(arrangement) {
  landscape_to_tiles(
    landscape   = example_landscapes[[arrangement]],
    arrangement = arrangement
  )
}) |>
  bind_rows()

node_layouts <- lapply(arrangements, function(arrangement) {
  make_arrangement_node_layout(
    landscape   = NULL,
    arrangement = arrangement
  ) |>
    mutate(
      arrangement = arrangement,
      arrangement_label = arrangement_labels[arrangement]
    )
}) |>
  stats::setNames(arrangements)

node_layout_data <- bind_rows(node_layouts)


#-----------------------------#
#-Analytical network layers---#
#-----------------------------#

# Compute G from space alone, then compute M* - 1 and E from the
# analytical pressure partitioning for every network x landscape
# replicate. G is averaged over landscapes, while M* - 1 and crop
# contributions retain network-level replication before summarising.
network_edges <- list()
g_matrix_summary <- list()
m_effect_replicates <- list()
spatial_effect_replicates <- list()
crop_effect_replicates <- list()

matrix_id <- 1L
crop_effect_id <- 1L

for (arrangement in arrangements) {

  arrangement_landscapes <- landscape_sets[[arrangement]]

  G_matrices <- lapply(arrangement_landscapes, function(landscape) {
    compute_spatial_plant_matrix(
      landscape      = landscape,
      neutral_cells  = neutral_cells,
      neighbourhoods = neighbourhoods
    )
  })

  G_mean <- matrix_mean(G_matrices)
  g_matrix_summary[[arrangement]] <- G_mean

  G_display <- normalize_spatial_matrix(G_mean)

  for (s in seq_len(nrow(panel_c_scenarios))) {

    scenario <- panel_c_scenarios[s, ]
    scenario_bundle <- network_bundles[[scenario$scenario_id]]

    for (network_id in seq_along(scenario_bundle$S_matrices)) {

      S <- scenario_bundle$S_matrices[[network_id]]

      M_sum <- matrix(0, nrow=ncol(S), ncol=ncol(S))
      E_sum <- matrix(0, nrow=ncol(S), ncol=ncol(S))
      crop_contribution_sum <- numeric(ncol(S))

      for (landscape_id in seq_along(arrangement_landscapes)) {

        landscape <- arrangement_landscapes[[landscape_id]]

        prediction <- predict_plant_pressure(
          landscape      = landscape,
          S              = S,
          neutral_cells  = neutral_cells,
          neighbourhoods = neighbourhoods
        )

        indirect_terms <- compute_realized_indirect_effects(
          plant_prediction = prediction
        )

        M <- indirect_terms$M_star - 1
        E <- indirect_terms$E
        neutral_crop_visit <- sum(prediction$neutral_plant_visit[crop_ids])

        M_sum <- M_sum + M
        E_sum <- E_sum + E

        crop_contribution_sum <- crop_contribution_sum +
          colSums(E[crop_ids, , drop=FALSE]) / neutral_crop_visit
      }

      M_mean <- M_sum / length(arrangement_landscapes)
      E_mean <- E_sum / length(arrangement_landscapes)
      crop_contribution_mean <- crop_contribution_sum /
        length(arrangement_landscapes)

      # Panels a and b focus on one chemical scenario. We still compute
      # crop contributions for all panel-c scenarios below.
      if (scenario$scenario_id == network_scenario_id) {

        m_effect_replicates[[matrix_id]] <- matrix_to_undirected_edges(
          symmetrize_matrix(M_mean),
          "M_minus_one"
        ) |>
          mutate(
            scenario_id = scenario$scenario_id,
            scenario_label = scenario$scenario_label,
            arrangement = arrangement,
            arrangement_label = unname(arrangement_labels[arrangement]),
            network_id = network_id
          )

        spatial_effect_replicates[[matrix_id]] <- matrix_to_undirected_edges(
          symmetrize_matrix(E_mean),
          "E_value"
        ) |>
          mutate(
            scenario_id = scenario$scenario_id,
            scenario_label = scenario$scenario_label,
            arrangement = arrangement,
            arrangement_label = unname(arrangement_labels[arrangement]),
            network_id = network_id
          )

        matrix_id <- matrix_id + 1L
      }

      crop_effect_replicates[[crop_effect_id]] <- data.frame(
        scenario_id = scenario$scenario_id,
        scenario_label = scenario$scenario_label,
        arrangement = arrangement,
        arrangement_label = unname(arrangement_labels[arrangement]),
        network_id = network_id,
        neighbour_group = c(plant_axis_levels[crop_ids], "Non-crops"),
        contribution = c(
          crop_contribution_mean[crop_ids],
          sum(crop_contribution_mean[noncrop_ids])
        ),
        stringsAsFactors=FALSE
      )

      crop_effect_id <- crop_effect_id + 1L
    }
  }

  # The M* - 1 layer shown in panel b is the network-replicate mean for
  # the focal chemical scenario. Width is supplied by the normalized
  # spatial exposure matrix G / V0_p.
  M_arrangement_mean <- m_effect_replicates |>
    bind_rows() |>
    filter(.data$arrangement == .env$arrangement) |>
    group_by(from, to) |>
    summarise(
      M_minus_one = mean(M_minus_one, na.rm=TRUE),
      .groups="drop"
    )

  M_matrix <- matrix(0, nrow=ncol(network_bundle$S_matrices[[1]]),
                     ncol=ncol(network_bundle$S_matrices[[1]]))

  for (i in seq_len(nrow(M_arrangement_mean))) {
    from_id <- M_arrangement_mean$from[i]
    to_id   <- M_arrangement_mean$to[i]
    value   <- M_arrangement_mean$M_minus_one[i]

    M_matrix[from_id, to_id] <- value
    M_matrix[to_id, from_id] <- value
  }

  network_edges[[arrangement]] <- make_network_edge_data(
    G           = G_display,
    M_minus_one = M_matrix,
    arrangement = arrangement,
    node_df     = node_layouts[[arrangement]]
  )
}

network_edge_data <- bind_rows(network_edges) |>
  mutate(
    # The diagonal of G is much larger than the off-diagonal spatial
    # exposure values. A fourth-root display scale keeps line width
    # monotonic in G while making between-species links visible.
    G_width = G_value ^ 0.25
  )
m_effect_replicates <- bind_rows(m_effect_replicates)
spatial_effect_replicates <- bind_rows(spatial_effect_replicates)
crop_effect_replicates <- bind_rows(crop_effect_replicates)

crop_effect_summary <- crop_effect_replicates |>
  group_by(scenario_id, scenario_label, arrangement,
           arrangement_label, neighbour_group) |>
  summarise(
    mean = mean(contribution, na.rm=TRUE),
    sd = sd(contribution, na.rm=TRUE),
    se = sd / sqrt(sum(!is.na(contribution))),
    .groups="drop"
  )


#-----------------------------#
#-Saving analytical outputs---#
#-----------------------------#

saveRDS(
  list(
    network_scenario = network_scenario,
    panel_c_scenarios = panel_c_scenarios,
    g_matrix_summary = g_matrix_summary,
    landscape_tiles = landscape_tiles,
    node_layout_data = node_layout_data,
    network_edge_data = network_edge_data,
    m_effect_replicates = m_effect_replicates,
    spatial_effect_replicates = spatial_effect_replicates,
    crop_effect_replicates = crop_effect_replicates,
    crop_effect_summary = crop_effect_summary
  ),
  here("outputs", "spatial_networks_supplementary.rds")
)


#-----------------------------#
#-Plotting helpers------------#
#-----------------------------#

# Edge widths, edge colours and the y-axis of panel c use the scales of
# Figure 3, so that the two figures can be compared directly. The scales
# are computed from the output saved by figure_3_spatial_networks.R.
figure_3 <- readRDS(here("outputs", "figure_3_spatial_networks.rds"))

g_width_limits <- range(figure_3$network_edge_data$G_width, na.rm=TRUE)

# Use a slightly clipped colour scale for M* - 1. The full range has a
# few large positive values, which otherwise make most negative links
# look grey. Clipping the outer 10% keeps sign and magnitude visible
# without changing the underlying M_minus_one values.
m_color_limit <- as.numeric(stats::quantile(
  abs(figure_3$network_edge_data$M_minus_one),
  probs=0.90,
  na.rm=TRUE
))

# Draw one spatial network panel. Edges are straight segments over the
# fixed hexagon plant layout used for the plant indirect-effect network
# in Figure 2.
#
# Arguments:
#   arrangement     - spatial arrangement label
#   show_background - whether to draw the example landscape underneath
#   colour_edges    - whether edge colour maps to M* - 1
#   show_legend     - whether to keep legends in this panel
#   show_title      - whether to show the arrangement title
#
# Returns a ggplot object.
plot_spatial_network_panel <- function(arrangement,
                                       show_background=TRUE,
                                       colour_edges=FALSE,
                                       show_legend=FALSE,
                                       show_title=TRUE,
                                       panel_tag=NULL) {

  panel_edges <- network_edge_data |>
    filter(.data$arrangement == .env$arrangement) |>
    arrange(G_value)

  panel_pair_edges <- panel_edges |>
    filter(!is_loop)

  panel_loop_paths <- panel_edges |>
    filter(is_loop) |>
    make_self_loop_paths()

  panel_nodes <- node_layout_data |>
    filter(.data$arrangement == .env$arrangement)

  panel_tiles <- landscape_tiles |>
    filter(.data$arrangement == .env$arrangement)

  p <- ggplot()

  if (show_background) {
    p <- p +
      geom_tile(
        data=panel_tiles,
        aes(x=x, y=y, fill=plant),
        width=unique(panel_tiles$tile_width),
        height=unique(panel_tiles$tile_width),
        alpha=0.28,
        linewidth=0
      ) +
      scale_fill_manual(values=pal_plants, guide="none")
  }

  # Both network rows use the same coordinate window. This keeps panel b
  # visually registered to the landscape-backed networks in panel a,
  # even though the background is not drawn in panel b.
  x_limits <- c(0, 1)
  y_limits <- c(0, 1)

  if (colour_edges) {
    p <- p +
      geom_segment(
        data=panel_pair_edges,
        aes(x=x, y=y, xend=xend, yend=yend,
            linewidth=G_width, color=M_minus_one),
        alpha=0.96,
        lineend="round"
      ) +
      geom_path(
        data=panel_loop_paths,
        aes(x=x, y=y, group=loop_id,
            linewidth=G_width, color=M_minus_one),
        alpha=0.96,
        lineend="round"
      ) +
      scale_color_gradient2(
        low=pal_effect["negative"],
        mid="#F7F7F7",
        high=pal_effect["positive"],
        midpoint=0,
        limits=c(-m_color_limit, m_color_limit),
        oob=scales::squish,
        name=expression(M[pq]^"*" - 1)
      )

  } else {
    p <- p +
      geom_segment(
        data=panel_pair_edges,
        aes(x=x, y=y, xend=xend, yend=yend,
            linewidth=G_width),
        color="grey30",
        alpha=0.82,
        lineend="round"
      ) +
      geom_path(
        data=panel_loop_paths,
        aes(x=x, y=y, group=loop_id,
            linewidth=G_width),
        color="grey30",
        alpha=0.82,
        lineend="round"
      )
  }

  # Nodes are drawn as colour-only plant markers. The small dark halo
  # keeps the white rim visible on the white network row.
  p <- p +
    geom_point(
      data=panel_nodes,
      aes(x=x, y=y, fill=plant),
      shape=21,
      size=7.70,
      color="grey12",
      stroke=0.35
    ) +
    geom_point(
      data=panel_nodes,
      aes(x=x, y=y, fill=plant),
      shape=21,
      size=7.25,
      color="white",
      stroke=1.20
    ) +
    scale_linewidth_continuous(
      range=c(0.28, 3.45),
      limits=g_width_limits,
      name=expression(G[pq]^0.25)
    ) +
    coord_equal(xlim=x_limits, ylim=y_limits,
                expand=FALSE, clip="off") +
    labs(
      tag=panel_tag,
      title=if (show_title) arrangement_labels[arrangement] else NULL,
      x=NULL,
      y=NULL
    ) +
    theme_void(base_size=12) +
    theme(
      plot.title=element_text(face="bold", size=14.6,
                              hjust=0.5, lineheight=0.92,
                              margin=margin(b=7)),
      plot.tag=element_text(face="bold", size=22),
      plot.tag.position=c(0.01, 0.99),
      panel.border=if (show_background) {
        element_rect(color="grey35", fill=NA, linewidth=0.55)
      } else {
        element_blank()
      },
      plot.margin=margin(5, 8, 5, 8),
      legend.position=ifelse(show_legend, "bottom", "none")
    )

  if (!show_background)
    p <- p + scale_fill_manual(values=pal_plants, guide="none")

  return(p)
}


#-----------------------------#
#-Panels a and b--------------#
#-----------------------------#

p1_panels <- lapply(seq_along(arrangements), function(i) {
  plot_spatial_network_panel(
    arrangement     = arrangements[i],
    show_background = TRUE,
    colour_edges    = FALSE,
    show_legend     = FALSE,
    show_title      = TRUE,
    panel_tag       = if (i == 1L) "a" else NULL
  )
})

p2_panels <- lapply(seq_along(arrangements), function(i) {
  plot_spatial_network_panel(
    arrangement     = arrangements[i],
    show_background = FALSE,
    colour_edges    = TRUE,
    show_legend     = FALSE,
    show_title      = FALSE,
    panel_tag       = if (i == 1L) "b" else NULL
  )
})

p1 <- wrap_plots(p1_panels, nrow=1)

p2 <- wrap_plots(p2_panels, nrow=1)


#-----------------------------#
#-Panel c: crop pressure------#
#-----------------------------#

crop_plot_data <- crop_effect_summary |>
  mutate(
    scenario_label = factor(
      scenario_label,
      levels=unname(panel_c_scenario_labels[panel_c_scenario_ids])
    ),
    arrangement = factor(arrangement, levels=arrangements),
    arrangement_label = factor(
      arrangement_label,
      levels=unname(arrangement_labels[arrangements])
    ),
    neighbour_group = factor(
      neighbour_group,
      levels=c(plant_axis_levels[crop_ids], "Non-crops")
    )
  )

# The y-axis limits are those of panel c of Figure 3
crop_y_limits <- range(
  c(figure_3$crop_effect_summary$mean - figure_3$crop_effect_summary$se,
    figure_3$crop_effect_summary$mean + figure_3$crop_effect_summary$se,
    0),
  na.rm=TRUE
)
crop_y_limits <- crop_y_limits + c(-0.08, 0.18) * diff(crop_y_limits)
crop_position <- position_dodge(width=0.52)

# Draw one crop-contribution panel aligned under one arrangement
# column. The arrangement identity is encoded by the column, while
# colour separates the two chemical scenarios.
#
# Arguments:
#   arrangement - spatial arrangement label
#   show_y_axis - whether to draw the shared y-axis
#   panel_tag   - optional panel tag for the first column
#
# Returns a ggplot object.
plot_crop_contribution_panel <- function(arrangement,
                                         show_y_axis=FALSE,
                                         panel_tag=NULL) {

  panel_data <- crop_plot_data |>
    filter(.data$arrangement == .env$arrangement)

  x_labels <- c(
    `Crop 1` = "C1",
    `Crop 2` = "C2",
    `Crop 3` = "C3",
    `Non-crops` = "Non-\ncrops"
  )

  p <- ggplot(
    panel_data,
    aes(x=neighbour_group, y=mean, color=scenario_label)
  ) +
    geom_hline(yintercept=0, color="grey48", linewidth=0.4) +
    geom_errorbar(
      aes(ymin=mean - se, ymax=mean + se),
      width=0.12,
      linewidth=0.62,
      position=crop_position
    ) +
    geom_point(
      size=3.0,
      position=crop_position
    ) +
    scale_x_discrete(labels=x_labels) +
    scale_color_manual(values=pal_scenarios, guide="none") +
    coord_cartesian(ylim=crop_y_limits, clip="off") +
    labs(
      tag=panel_tag,
      x=NULL,
      y=if (show_y_axis) "Relative effect to crops" else NULL
    ) +
    theme_pubr(base_size=14) +
    theme(
      plot.tag=element_text(face="bold", size=22),
      plot.tag.position=c(0.01, 1.12),
      axis.title.y=if (show_y_axis) {
        element_text(size=axis_title_size,
                     margin=margin(0, 8, 0, 0))
      } else {
        element_blank()
      },
      axis.text.x=element_text(size=13.4, lineheight=0.9),
      axis.text.y=if (show_y_axis) {
        element_text(size=axis_text_size)
      } else {
        element_blank()
      },
      axis.ticks.y=if (show_y_axis) element_line() else element_blank(),
      axis.line.y=if (show_y_axis) element_line() else element_blank(),
      panel.grid.major.x=element_blank(),
      panel.grid.minor=element_blank(),
      panel.border=element_rect(color="grey35", fill=NA,
                                linewidth=0.5),
      plot.margin=margin(6, 8, 4, 8)
    )

  return(p)
}

p3_panels <- lapply(seq_along(arrangements), function(i) {
  plot_crop_contribution_panel(
    arrangement = arrangements[i],
    show_y_axis = i == 1L,
    panel_tag   = if (i == 1L) "c" else NULL
  )
})

p3 <- wrap_plots(p3_panels, nrow=1)


#-----------------------------#
#-Figure legend strip---------#
#-----------------------------#

# A compact legend strip spells out only the visual grammar needed to
# read panel c and the node colours. Because this figure has two columns
# instead of the four columns of Figure 3, the plant species are shown
# on the left and the chemical scenarios are stacked on the right.
legend_crop_nodes <- data.frame(
  x = c(0.275, 0.320, 0.365),
  y = 0.62,
  plant = factor(plant_axis_levels[crop_ids], levels=plant_axis_levels),
  stringsAsFactors=FALSE
)

legend_noncrop_nodes <- data.frame(
  x = c(0.275, 0.320, 0.365),
  y = 0.30,
  plant = factor(plant_axis_levels[noncrop_ids], levels=plant_axis_levels),
  stringsAsFactors=FALSE
)

legend_scenarios <- data.frame(
  x = c(0.470, 0.470),
  y = c(0.50, 0.16),
  scenario_label = factor(
    unname(panel_c_scenario_labels[panel_c_scenario_ids]),
    levels=unname(panel_c_scenario_labels[panel_c_scenario_ids])
  ),
  label = unname(panel_c_scenario_labels[panel_c_scenario_ids]),
  stringsAsFactors=FALSE
)

p_legend <- ggplot() +
  annotate(
    "text",
    x=0.250,
    y=0.62,
    label="Crop species:",
    hjust=1,
    vjust=0.5,
    fontface="bold",
    size=5.0
  ) +
  geom_point(
    data=legend_crop_nodes,
    aes(x=x, y=y, fill=plant),
    shape=21,
    size=5.0,
    color="grey12",
    stroke=0.30
  ) +
  geom_point(
    data=legend_crop_nodes,
    aes(x=x, y=y, fill=plant),
    shape=21,
    size=4.65,
    color="white",
    stroke=0.95
  ) +
  annotate(
    "text",
    x=0.250,
    y=0.30,
    label="Non-crop species:",
    hjust=1,
    vjust=0.5,
    fontface="bold",
    size=5.0
  ) +
  geom_point(
    data=legend_noncrop_nodes,
    aes(x=x, y=y, fill=plant),
    shape=21,
    size=5.0,
    color="grey12",
    stroke=0.30
  ) +
  geom_point(
    data=legend_noncrop_nodes,
    aes(x=x, y=y, fill=plant),
    shape=21,
    size=4.65,
    color="white",
    stroke=0.95
  ) +
  annotate(
    "text",
    x=0.455,
    y=0.84,
    label="Phytochemical diversity scenario:",
    hjust=0,
    vjust=0.5,
    fontface="bold",
    size=5.0
  ) +
  geom_point(
    data=legend_scenarios,
    aes(x=x, y=y, color=scenario_label),
    size=3.6
  ) +
  geom_text(
    data=legend_scenarios,
    aes(x=x + 0.030, y=y, label=label),
    hjust=0,
    vjust=0.5,
    lineheight=0.86,
    size=4.4
  ) +
  scale_fill_manual(values=pal_plants, guide="none") +
  scale_color_manual(values=pal_scenarios, guide="none") +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_void() +
  theme(plot.margin=margin(0, 10, 0, 10))


#-----------------------------#
#-Building and saving figure--#
#-----------------------------#

fig_supp <- wrap_plots(
  p1,
  p2,
  p3,
  p_legend,
  ncol=1,
  heights=c(1.00, 1.00, 0.72, 0.23)
) &
  theme(plot.margin=margin(6, 8, 6, 8))

# Two columns instead of the four columns of Figure 3, with the same
# panel sizes
ggsave(
  filename=here("figures", "spatial_networks_supplementary.pdf"),
  plot=fig_supp,
  width=7.8,
  height=11.25,
  device=cairo_pdf
)

ggsave(
  filename=here("figures", "spatial_networks_supplementary.png"),
  plot=fig_supp,
  width=7.8,
  height=11.25,
  dpi=600
)

cat("Figure saved to figures/spatial_networks_supplementary.pdf\n")
