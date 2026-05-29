#----------------------------------------------------------#
#-load_network_bundle.R-----------------------------------#
#----------------------------------------------------------#
#
# Retrieve network bundles used by the project analyses. The current
# manuscript figures should use the network sets saved by the spatial
# simulation script, because those are the exact plant-herbivore
# networks used to generate the spatial herbivore-pressure outputs.
#
# Input  : chemistry coordinates (k, n_cross, herbivore_scenario)
#          and, for legacy analyses, an already loaded
#          network_matrices list
# Output : one network bundle containing C, H, and S matrices


#-----------------------------#
#-File helpers----------------#
#-----------------------------#

# Build file labels using the same rule as the spatial simulation
# script. Keeping the rule here avoids silently looking for a different
# filename convention when scenario names contain punctuation.
safe_network_file_label <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

# Return the expected path for one saved spatial-simulation network
# set. These files are written by scripts/main_simulations_theoretical.R
# before the corresponding arrangement simulations are run.
#
# Arguments:
#   k                  - integer, number of generalist compounds
#   n_cross            - integer, number of cross compounds
#   herbivore_scenario - character, one of "specialists_only",
#                        "generalist_only", or "mixed"
#   network_set_dir    - directory containing saved network_set_*.rds
#
# Returns a file path.
spatial_network_set_file <- function(k, n_cross,
                                     herbivore_scenario="mixed",
                                     network_set_dir=here(
                                       "outputs", "spatial_simulations",
                                       "network_sets"
                                     )) {

  filename <- sprintf(
    "network_set_k%02d_ncross%02d_%s.rds",
    as.integer(k),
    as.integer(n_cross),
    safe_network_file_label(herbivore_scenario)
  )

  return(file.path(network_set_dir, filename))
}


#-----------------------------#
#-Spatial network sets--------#
#-----------------------------#

# Load the exact network bundle saved by the spatial simulation
# pipeline for one chemistry-by-herbivore scenario.
#
# Arguments:
#   k                  - integer, number of generalist compounds
#   n_cross            - integer, number of cross compounds
#   herbivore_scenario - character, one of "specialists_only",
#                        "generalist_only", or "mixed"
#   network_set_dir    - directory containing saved network_set_*.rds
#
# Returns the saved network bundle.
load_spatial_network_bundle <- function(k, n_cross,
                                        herbivore_scenario="mixed",
                                        network_set_dir=here(
                                          "outputs", "spatial_simulations",
                                          "network_sets"
                                        )) {

  path <- spatial_network_set_file(
    k                  = k,
    n_cross            = n_cross,
    herbivore_scenario = herbivore_scenario,
    network_set_dir    = network_set_dir
  )

  if (!file.exists(path))
    stop("Missing spatial simulation network set: ", path,
         ". Run scripts/main_simulations_theoretical.R first.")

  bundle <- readRDS(path)

  required_fields <- c(
    "k", "n_cross", "herbivore_scenario",
    "plant_roles", "herbivore_types",
    "C_matrices", "H_matrices", "S_matrices"
  )

  if (!all(required_fields %in% names(bundle)))
    stop("Spatial simulation network set is missing required fields: ",
         paste(setdiff(required_fields, names(bundle)), collapse=", "), ".")

  return(bundle)
}

# Load one spatial-simulation network bundle for every row in a
# scenario table. The table must contain k and n_cross; if it also
# contains scenario_id, those identifiers are used as list names.
#
# Arguments:
#   scenario_table     - data frame with k and n_cross columns
#   herbivore_scenario - character, one of "specialists_only",
#                        "generalist_only", or "mixed"
#   network_set_dir    - directory containing saved network_set_*.rds
#
# Returns a named list of saved network bundles.
load_spatial_network_bundles <- function(scenario_table,
                                         herbivore_scenario="mixed",
                                         network_set_dir=here(
                                           "outputs", "spatial_simulations",
                                           "network_sets"
                                         )) {

  required_columns <- c("k", "n_cross")

  if (!all(required_columns %in% names(scenario_table)))
    stop("scenario_table must contain columns: ",
         paste(required_columns, collapse=", "), ".")

  bundles <- lapply(seq_len(nrow(scenario_table)), function(i) {
    load_spatial_network_bundle(
      k                  = scenario_table$k[i],
      n_cross            = scenario_table$n_cross[i],
      herbivore_scenario = herbivore_scenario,
      network_set_dir    = network_set_dir
    )
  })

  if ("scenario_id" %in% names(scenario_table))
    names(bundles) <- scenario_table$scenario_id

  return(bundles)
}


#-----------------------------#
#-Legacy bundle lookup--------#
#-----------------------------#

# Find the unique network bundle matching one chemistry scenario from
# the independently generated outputs/network_matrices.rds object.
# Retained for backwards compatibility with exploratory scripts, but
# manuscript figures should prefer load_spatial_network_bundle().
#
# Arguments:
#   network_matrices   - list of network bundles from
#                        network_matrices.rds
#   k                  - integer, number of generalist compounds
#   n_cross            - integer, number of cross compounds
#   herbivore_scenario - character, one of "specialists_only",
#                        "generalist_only", or "mixed"
#
# Returns the single matching list element from network_matrices.
get_matrix_bundle <- function(network_matrices, k, n_cross,
                              herbivore_scenario="mixed") {

  idx <- which(vapply(network_matrices, function(x) {
    identical(as.integer(x$k), as.integer(k)) &&
      identical(as.integer(x$n_cross), as.integer(n_cross)) &&
      identical(x$herbivore_scenario, herbivore_scenario)
  }, logical(1)))

  if (length(idx) != 1L)
    stop("Could not uniquely identify the ", herbivore_scenario,
         " network bundle for k=", k, ", n_cross=", n_cross, ".")

  return(network_matrices[[idx]])
}
