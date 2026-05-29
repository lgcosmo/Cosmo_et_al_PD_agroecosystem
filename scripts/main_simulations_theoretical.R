#----------------------------------------------------------#
#-main_simulations_theoretical.R---------------------------#
#----------------------------------------------------------#
#
# Run the theoretical spatial simulations across all chemistry
# scenarios and spatial arrangements. Each chemistry scenario defines a
# signed herbivore x plant suitability matrix, S = H C', for every
# chemically mediated plant-herbivore network replicate. The movement
# code later transforms S into W = exp(S), so herbivores move among
# neighboring cells according to positive suitability weights.
#
# For each chemistry scenario, one network set is generated and
# reused across every arrangement. This keeps the chemical interaction
# structure fixed while spatial design changes realized herbivore
# pressure.
#
# Each arrangement is saved immediately as an individual RDS file so
# the full sweep does not accumulate in memory.
#
# The shared network set used for each chemistry scenario is saved
# once so the exact C, H, and S matrices remain available without
# duplicating them for every spatial arrangement.
#
# Input  : src/*.R source files
# Output : outputs/spatial_simulations/raw/*.rds
#          outputs/spatial_simulations/network_sets/*.rds

library(here)
library(dplyr)
library(purrr)
library(furrr)
library(future)

source(here("src", "project_settings.R"))
source(here("src", "define_compound_classes.R"))
source(here("src", "gen_C_matrix.R"))
source(here("src", "gen_H_matrix.R"))
source(here("src", "gen_networks.R"))
source(here("src", "create_landscape.R"))
source(here("src", "grid_neighbourhoods.R"))
source(here("src", "transition_matrices.R"))
source(here("src", "get_stationary.R"))
source(here("src", "stationary_distributions.R"))
source(here("src", "spatial_simulation_helpers.R"))


#-----------------------------#
#-Community definition--------#
#-----------------------------#

# Shared plant roles, plant proportions, and herbivore scenarios
# are loaded from src/project_settings.R above.

#-----------------------------#
#-Simulation grid-------------#
#-----------------------------#

N_networks   <- 50L
N_landscapes <- 30L
L            <- landscape_size

arrangements <- all_arrangements

chemistry_grid <- expand.grid(
  k                  = 0:6,
  n_cross            = 0:3,
  herbivore_scenario = names(herbivore_scenarios),
  stringsAsFactors   = FALSE
)

output_dir              <- here("outputs", "spatial_simulations")
output_dir_raw          <- file.path(output_dir, "raw")
output_dir_network_sets <- file.path(output_dir, "network_sets")

dir.create(output_dir_raw, showWarnings=FALSE, recursive=TRUE)
dir.create(output_dir_network_sets, showWarnings=FALSE, recursive=TRUE)

cat(sprintf("Running %d chemistry scenarios x %d networks x %d arrangements x %d landscapes.\n",
            nrow(chemistry_grid), N_networks, length(arrangements),
            N_landscapes))


#-----------------------------#
#-Parallel setup--------------#
#-----------------------------#

n_workers <- max(1L, parallel::detectCores() - 1L)
plan(multisession, workers=n_workers)
cat(sprintf("Parallel plan: multisession with %d workers.\n", n_workers))


#-----------------------------#
#-File helpers----------------#
#-----------------------------#

safe_file_label <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

scenario_file <- function(k, n_cross, herbivore_scenario, arrangement) {

  filename <- sprintf(
    "sim_k%02d_ncross%02d_%s_%s.rds",
    k,
    n_cross,
    safe_file_label(herbivore_scenario),
    safe_file_label(arrangement)
  )

  return(file.path(output_dir_raw, filename))
}

network_set_file <- function(k, n_cross, herbivore_scenario) {

  filename <- sprintf(
    "network_set_k%02d_ncross%02d_%s.rds",
    k,
    n_cross,
    safe_file_label(herbivore_scenario)
  )

  return(file.path(output_dir_network_sets, filename))
}


#-----------------------------#
#-Simulation functions--------#
#-----------------------------#

# Run one arrangement using an already generated network set. The same
# S matrices are reused for every arrangement within a chemistry
# scenario, so differences among arrangements reflect spatial design
# rather than different plant-herbivore networks.
run_arrangement <- function(k, n_cross, herbivore_scenario, arrangement,
                            networks) {

  landscapes <- generate_landscape(
    N_landscapes = N_landscapes,
    proportions  = plant_proportions,
    L            = L,
    arrangement  = arrangement,
    border_width = 2L
  )

  # Each landscape replicate contains a fresh spatial realization.
  # Structured arrangements randomize crop identities across blocks
  # or crop-sequence phases inside generate_landscape(); there is no
  # additional relabelling loop in this workflow.
  replicate_results <- lapply(seq_along(landscapes), function(l_idx) {
    run_landscape_replicate(
      landscape              = landscapes[[l_idx]],
      landscape_replicate_id = l_idx,
      plant_roles            = plant_roles,
      networks               = networks
    )
  })

  cell_results_df  <- map_dfr(replicate_results, "cell_results")
  plant_results_df <- map_dfr(replicate_results, "plant_results")

  append_labels <- function(results_df) {

    results_df$k                  <- k
    results_df$n_cross            <- n_cross
    results_df$herbivore_scenario <- herbivore_scenario
    results_df$arrangement        <- arrangement

    return(results_df)
  }

  cell_results_df  <- append_labels(cell_results_df)
  plant_results_df <- append_labels(plant_results_df)

  return(list(
    cell_results  = cell_results_df,
    plant_results = plant_results_df
  ))
}

# Generate one shared network set for a chemistry scenario, then run
# every spatial arrangement with that same set. The saved network set
# is the chemical input used to produce all herbivore-pressure outputs
# for this scenario.
write_chemistry_scenario <- function(k, n_cross, herbivore_scenario) {

  herbivore_types <- herbivore_scenarios[[herbivore_scenario]]

  network_set_id <- sprintf(
    "k%02d_ncross%02d_%s",
    k,
    n_cross,
    safe_file_label(herbivore_scenario)
  )

  cat("Generating shared network set ", network_set_id, "\n", sep="")

  networks <- generate_networks(
    N_networks      = N_networks,
    plant_roles     = plant_roles,
    herbivore_types = herbivore_types,
    k               = k,
    n_cross         = n_cross,
    p_attract       = 0.8,
    p_repel         = 0.7,
    p_gen_crop      = 0.3,
    p_gen_respond   = 0.4
  )

  # Save the exact shared network ensemble used by all arrangements
  # within this chemistry scenario. These matrices define the
  # plant-herbivore interactions that generate indirect effects among
  # plants once spatial arrangement filters local movement.
  saveRDS(
    list(
      k                  = k,
      n_cross            = n_cross,
      herbivore_scenario = herbivore_scenario,
      network_set_id     = network_set_id,
      plant_roles        = plant_roles,
      herbivore_types    = herbivore_types,
      compound_classes   = networks$compound_classes,
      C_matrices         = networks$plant_compound_matrices,
      H_matrices         = networks$herbivore_compound_matrices,
      S_matrices         = networks$plant_herbivore_networks
    ),
    network_set_file(k, n_cross, herbivore_scenario)
  )

  arrangement_files <- lapply(arrangements, function(arrangement) {

    out <- scenario_file(k, n_cross, herbivore_scenario, arrangement)

    cat("Running ", basename(out), "\n", sep="")

    results <- run_arrangement(
      k                  = k,
      n_cross            = n_cross,
      herbivore_scenario = herbivore_scenario,
      arrangement        = arrangement,
      networks           = networks
    )

    saveRDS(
      list(
        cell_results  = results$cell_results,
        plant_results = results$plant_results
      ),
      out
    )

    rm(results)

    return(out)
  })

  invisible(arrangement_files)
}


#-----------------------------#
#-Parallel simulation loop----#
#-----------------------------#

future_pwalk(
  chemistry_grid,
  function(k, n_cross, herbivore_scenario) {
    write_chemistry_scenario(k, n_cross, herbivore_scenario)
  },
  .options=furrr_options(seed=TRUE)
)

plan(sequential)

cat("Done.\n")
cat("  Raw simulation files: outputs/spatial_simulations/raw/*.rds\n")
cat("  Shared network sets: outputs/spatial_simulations/network_sets/*.rds\n")
cat("  Next step: run scripts/postprocess_spatial_simulations.R\n")
