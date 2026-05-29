#----------------------------------------------------------#
#-spatial_simulation_helpers.R-----------------------------#
#----------------------------------------------------------#
#
# Helper function for the spatial simulations. Each landscape
# replicate is run directly against the full network set. The
# transition matrices convert the suitability matrix S into
# local movement probabilities, and the stationary distributions give
# the long-term herbivore pressure, pi_h(i), on each cell.
#
# Results are returned at both cell and plant level so later scripts
# can compare chemically mediated herbivore pressure against the
# null model baseline.
#
# Requires: dplyr, and functions from transition_matrices.R,
# stationary_distributions.R, and create_landscape.R, all loaded
# by the calling script.


#-----------------------------#
#-Landscape replicate runner--#
#-----------------------------#

# Run one landscape replicate against the full network set and return
# cell-level and plant-level herbivore-pressure summaries.
#
# Arguments:
#   landscape              - L x L integer matrix of plant IDs
#   landscape_replicate_id - integer label for this replicate
#   plant_roles            - character vector mapping plant IDs to
#                            roles ("crop", "companion", "spontaneous")
#   networks               - list with element $plant_herbivore_networks
#                            (list of signed suitability matrices S)
#
# Returns a list with:
#   cell_results  - data frame with one row per cell x herbivore x
#                   network. long_term_visit_frequency stores the
#                   stationary pressure probability pi_h(i).
#   plant_results - data frame with pi_h(i) summed by plant species
#                   within each network x herbivore.
run_landscape_replicate <- function(landscape,
                                    landscape_replicate_id,
                                    plant_roles,
                                    networks) {

  mk_mat <- transition_matrices(
    landscapes_list = list(landscape),
    networks_list   = networks$plant_herbivore_networks
  )

  analysis <- stationary_distributions(
    transition_matrices_nested_list = mk_mat,
    landscapes_list                 = list(landscape)
  )

  # There is one landscape in this helper call, so
  # results_dataframes[[1]] holds one data frame per network
  # replicate.
  results <- bind_rows(analysis$results_dataframes[[1]]) |>
    mutate(
      landscape_id = landscape_replicate_id,
      plant_category = ifelse(
        plant_roles[plant_id] == "crop",
        "crop",
        "non-crop"
      )
    )

  cell_results <- results

  plant_results <- results |>
    group_by(landscape_id, network_id, herbivore_species,
             plant_id, plant_category) |>
    summarise(
      long_term_visit_frequency = sum(long_term_visit_frequency,
                                      na.rm=TRUE),
      .groups="drop"
    )

  return(list(
    cell_results  = cell_results,
    plant_results = plant_results
  ))
}
