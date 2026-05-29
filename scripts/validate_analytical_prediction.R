#----------------------------------------------------------#
#-validate_analytical_prediction.R-------------------------#
#----------------------------------------------------------#
#
# Validate the plant-level herbivore-pressure identity
#
#   Vbar_p / V0_p = 1 + sum_q E_pq / V0_p,
#
# with
#
#   E_pq = G_pq (M*_pq - 1).
#
# The script uses three saved suitability matrices from one focal
# mixed-herbivore chemistry scenario, reruns a small set of numerical
# Markov-chain simulations, and compares the landscape-averaged
# plant-level herbivore pressure with the analytical reconstruction
# from the spatially filtered indirect-effect matrix E.
#
# Input  : outputs/spatial_simulations/network_sets/*.rds
#          src/*.R source files
# Output : outputs/analytical_prediction_tests/
#          analytical_prediction_validation.rds
#          figures/fig_analytical_prediction_validation.pdf

library(here)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(purrr)

source(here("src", "project_settings.R"))
source(here("src", "project_labels.R"))
source(here("src", "neutral_movement_baseline.R"))
source(here("src", "create_landscape.R"))
source(here("src", "grid_neighbourhoods.R"))
source(here("src", "transition_matrices.R"))
source(here("src", "get_stationary.R"))
source(here("src", "analytical_spatial_predictions.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("outputs", "analytical_prediction_tests"),
           showWarnings=FALSE, recursive=TRUE)
dir.create(here("figures"), showWarnings=FALSE, recursive=TRUE)

set.seed(42)

L <- landscape_size

k_test       <- 4L
n_cross_test <- 0L
network_ids  <- 1:3

arrangements <- c(
  "diversified_border",
  "blocks_diversified_streets",
  "intercrop_diversified_streets"
)

N_landscapes <- 3L

neutral_cells <- compute_neutral_cell_visitation(L)
neighbourhoods <- get_local_neighbourhoods(L)


#-----------------------------#
#-Loading networks------------#
#-----------------------------#

network_set_path <- here(
  "outputs", "spatial_simulations", "network_sets",
  sprintf("network_set_k%02d_ncross%02d_mixed.rds",
          k_test, n_cross_test)
)

if (!file.exists(network_set_path))
  stop("Missing saved simulation network set: ", network_set_path)

network_set <- readRDS(network_set_path)
S_list <- network_set$S_matrices[network_ids]


#-----------------------------#
#-Generating landscapes-------#
#-----------------------------#

test_landscapes <- lapply(arrangements, function(arrangement) {
  generate_landscape(
    N_landscapes = N_landscapes,
    proportions  = plant_proportions,
    L            = L,
    arrangement  = arrangement,
    border_width = 2L
  )
})

names(test_landscapes) <- arrangements


#-----------------------------#
#-Running the validation------#
#-----------------------------#

replicate_results <- list()
result_id <- 1L

for (arrangement in arrangements) {

  landscapes <- test_landscapes[[arrangement]]

  for (n in seq_along(S_list)) {

    S <- S_list[[n]]

    for (l in seq_along(landscapes)) {

      landscape <- landscapes[[l]]

      transition_result <- transition_matrices(
        landscapes_list = list(landscape),
        networks_list   = list(S)
      )[[1]][[1]]

      numerical_visits <- lapply(transition_result, get_stationary)
      numerical_matrix <- do.call(rbind, numerical_visits)

      plant_by_id <- as.vector(t(landscape))

      numerical_plant_visits <- t(vapply(seq_len(nrow(S)), function(h) {
        tapply(
          numerical_matrix[h, ],
          factor(plant_by_id, levels=seq_len(ncol(S))),
          sum
        )
      }, numeric(ncol(S))))

      plant_prediction <- predict_plant_pressure(
        landscape      = landscape,
        S              = S,
        neutral_cells  = neutral_cells,
        neighbourhoods = neighbourhoods
      )

      indirect_prediction <- compute_realized_indirect_effects(
        plant_prediction = plant_prediction
      )

      replicate_results[[result_id]] <- data.frame(
        arrangement = arrangement,
        network_id = network_ids[n],
        landscape_id = l,
        plant_id = seq_len(ncol(S)),
        plant_role = plant_roles,
        numerical_mean_visit = colMeans(numerical_plant_visits),
        analytical_mean_visit = plant_prediction$plant_mean_exact,
        neutral_plant_visit = plant_prediction$neutral_plant_visit,
        excess_visit = indirect_prediction$excess_visit
      )

      result_id <- result_id + 1L
    }
  }
}

replicate_results <- bind_rows(replicate_results)


#-----------------------------#
#-Landscape averages----------#
#-----------------------------#

plant_level_results <- replicate_results |>
  group_by(arrangement, network_id, plant_id, plant_role) |>
  summarise(
    numerical_mean_visit = mean(numerical_mean_visit),
    analytical_mean_visit = mean(analytical_mean_visit),
    neutral_plant_visit = mean(neutral_plant_visit),
    excess_visit = mean(excess_visit),
    .groups="drop"
  ) |>
  mutate(
    plant_species = names(plant_proportions)[plant_id],
    numerical_relative_visit =
      numerical_mean_visit / neutral_plant_visit,
    analytical_relative_visit_from_E =
      1 + excess_visit / neutral_plant_visit,
    analytical_mean_visit_from_E =
      neutral_plant_visit + excess_visit,
    absolute_error_visit =
      abs(numerical_mean_visit - analytical_mean_visit_from_E),
    relative_error_visit =
      abs(numerical_relative_visit -
            analytical_relative_visit_from_E)
  )

fit_summary <- plant_level_results |>
  group_by(arrangement, network_id) |>
  summarise(
    max_abs_error_mean_visit = max(absolute_error_visit),
    max_abs_error_relative_visit = max(relative_error_visit),
    .groups="drop"
  )


#-----------------------------#
#-Diagnostic figure-----------#
#-----------------------------#

arrangement_labels <- c(
  diversified_border = "Diversified border",
  blocks_diversified_streets = "Crop blocks with\ndiversified alleys",
  intercrop_diversified_streets = "Intercrop with\ndiversified alleys"
)

plant_palette <- plant_role_palette

plot_data <- plant_level_results |>
  mutate(
    arrangement_label = factor(
      arrangement_labels[arrangement],
      levels=unname(arrangement_labels[arrangements])
    ),
    plant_role = factor(
      plant_role,
      levels=c("crop", "companion", "spontaneous")
    )
  )

fig <- ggplot(
  plot_data,
  aes(x=numerical_relative_visit,
      y=analytical_relative_visit_from_E,
      color=plant_role,
      shape=factor(network_id))
) +
  geom_abline(slope=1, intercept=0, color="black", linewidth=0.45) +
  geom_point(size=2.4, alpha=0.85) +
  facet_wrap(~ arrangement_label, nrow=1) +
  scale_color_manual(
    values=plant_palette,
    breaks=c("crop", "companion", "spontaneous"),
    labels=c("Crop", "Companion", "Spontaneous"),
    name="Plant role"
  ) +
  scale_shape_manual(
    values=c(16, 17, 15),
    labels=paste("Network", network_ids),
    name=NULL
  ) +
  coord_equal() +
  labs(
    x="Numerical relative herbivore pressure",
    y=expression("Analytical relative herbivore pressure from " * E[pq])
  ) +
  theme_pubr(base_size=13) +
  theme(
    legend.position="bottom",
    strip.text=element_text(face="bold")
  )

ggsave(
  filename=here("figures", "fig_analytical_prediction_validation.pdf"),
  plot=fig,
  width=9.2,
  height=3.8,
  device=cairo_pdf
)

ggsave(
  filename=here("figures", "fig_analytical_prediction_validation.png"),
  plot=fig,
  width=9.2,
  height=3.8,
  dpi=300
)


#-----------------------------#
#-Saving outputs--------------#
#-----------------------------#

saveRDS(
  list(
    replicate_results = replicate_results,
    plant_level_results = plant_level_results,
    fit_summary = fit_summary,
    test_landscapes = test_landscapes
  ),
  here("outputs", "analytical_prediction_tests",
       "analytical_prediction_validation.rds")
)

cat("Indirect-effect decomposition validation complete.\n")
cat("  Scenario tested: k=", k_test,
    ", n_cross=", n_cross_test,
    ", herbivore_scenario=mixed\n", sep="")
cat("  Maximum absolute error in mean plant-level herbivore pressure: ",
    signif(max(fit_summary$max_abs_error_mean_visit), 4), "\n", sep="")
cat("  Maximum absolute error in relative plant-level herbivore pressure: ",
    signif(max(fit_summary$max_abs_error_relative_visit), 4), "\n", sep="")
cat("  Figure saved to figures/fig_analytical_prediction_validation.pdf\n")
