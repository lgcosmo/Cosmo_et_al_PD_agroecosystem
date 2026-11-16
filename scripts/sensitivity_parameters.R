#----------------------------------------------------------#
#-sensitivity_parameters.R---------------------------------#
#----------------------------------------------------------#
#
# Sensitivity analysis of the parameters that generate the chemically
# mediated plant-herbivore networks.
#
# The networks of the main analyses depend on four probabilities and on
# the composition of the herbivore assemblage:
#
#   p_attract          - probability that a specialist herbivore is
#                        attracted to the crop-associated compound of
#                        its focal crop
#   p_repel            - probability that a specialist herbivore is
#                        repelled by the crop-associated compounds of
#                        other crops
#   p_gen_respond      - probability that a herbivore responds to a
#                        generalist compound
#   p_gen_crop         - probability that a crop produces each
#                        generalist compound (compound richness of crops)
#   herbivore_scenario - only crop specialists, the mixed assemblage, or
#                        only generalists
#
# The script varies one parameter at a time, keeping the others at the
# values of the main analyses, and tests whether two results hold:
#
#   1. The preference of herbivores for crops and crop self-reinforcement
#      are lowest at intermediate compound richness of non-crop plants.
#
#   2. Non-crop plants that share crop-associated compounds with crops
#      increase the preference of herbivores for crops.
#
# Input  : src/*.R source files that generate the C and H matrices
# Output : outputs/sensitivity_parameters.rds

library(here)
library(dplyr)

source(here("src", "project_settings.R"))
source(here("src", "define_compound_classes.R"))
source(here("src", "gen_C_matrix.R"))
source(here("src", "gen_H_matrix.R"))
source(here("src", "compute_network_metrics.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("outputs"), showWarnings=FALSE, recursive=TRUE)

set.seed(42)

# Replicate networks per case, level of compound richness, and level of
# chemical overlap
N_networks <- 1000L

# Parameter values of the main analyses
default_parameters <- list(
  p_attract          = 0.8,
  p_repel            = 0.7,
  p_gen_respond      = 0.4,
  p_gen_crop         = 0.3,
  herbivore_scenario = "mixed"
)

# Values explored for each parameter. The second value of each
# parameter is the one used in the main analyses.
parameter_values <- list(
  p_attract          = c(0.6, 0.8, 1.0),
  p_repel            = c(0.5, 0.7, 0.9),
  p_gen_respond      = c(0.2, 0.4, 0.6),
  p_gen_crop         = c(0.1, 0.3, 0.5),
  herbivore_scenario = c("specialists_only", "mixed", "generalist_only")
)

# Compound richness of non-crop plants (k) and number of crop-associated
# compounds that non-crop plants share with crops (n_cross)
k_values       <- 0:6
n_cross_values <- c(0L, 3L)

compound_classes <- define_compound_classes(plant_roles)


#-----------------------------#
#-Sensitivity cases-----------#
#-----------------------------#

# One row per case. Each case changes a single parameter, and the level
# gives the position of its value among the three values explored.
sensitivity_cases <- lapply(names(parameter_values), function(parameter) {
  data.frame(
    parameter = parameter,
    value     = as.character(parameter_values[[parameter]]),
    level     = c("lower", "default", "higher"),
    stringsAsFactors=FALSE
  )
})

sensitivity_cases <- do.call(rbind, sensitivity_cases)


#-----------------------------#
#-Network metrics-------------#
#-----------------------------#

# Generate one plant-herbivore network and compute the two quantities
# followed in the sensitivity analysis.
#
# Arguments:
#   k          - generalist compounds per non-crop plant
#   n_cross    - crop-associated compounds per non-crop plant
#   parameters - list with p_attract, p_repel, p_gen_respond, p_gen_crop,
#                and herbivore_scenario
#
# Returns a numeric vector with the preference of herbivores for crops
# and the mean crop self-reinforcement.
generate_network_metrics <- function(k, n_cross, parameters) {

  C <- generate_C_matrix(
    plant_roles=plant_roles,
    compound_classes=compound_classes,
    k=k,
    n_cross=n_cross,
    p_gen_crop=parameters$p_gen_crop
  )

  H <- generate_H_matrix(
    herbivore_types=herbivore_scenarios[[parameters$herbivore_scenario]],
    compound_classes=compound_classes,
    p_attract=parameters$p_attract,
    p_repel=parameters$p_repel,
    p_gen_respond=parameters$p_gen_respond
  )

  # Signed suitability network and herbivore preference network
  S <- H %*% t(C)
  P <- compute_herbivore_preference_network(S)

  network_metrics <- c(
    crop_preference    = compute_total_crop_preference(P, plant_roles),
    self_reinforcement =
      compute_mean_crop_self_indirect_effect(P, plant_roles)
  )

  return(network_metrics)
}

# Summarise the network metrics of one set of parameters across all
# levels of compound richness and chemical overlap.
#
# Arguments:
#   parameters - list with the five parameters of the networks
#
# Returns a data frame with the mean and standard error of each metric
# across replicate networks, for each combination of k and n_cross.
summarise_parameter_set <- function(parameters) {

  richness_grid <- expand.grid(
    k       = k_values,
    n_cross = n_cross_values
  )

  grid_summary <- lapply(seq_len(nrow(richness_grid)), function(g) {

    replicates <- replicate(
      N_networks,
      generate_network_metrics(
        k=richness_grid$k[g],
        n_cross=richness_grid$n_cross[g],
        parameters=parameters
      )
    )

    data.frame(
      k                       = richness_grid$k[g],
      n_cross                 = richness_grid$n_cross[g],
      crop_preference_mean    = mean(replicates["crop_preference", ]),
      crop_preference_se      = sd(replicates["crop_preference", ]) /
        sqrt(N_networks),
      self_reinforcement_mean = mean(replicates["self_reinforcement", ]),
      self_reinforcement_se   = sd(replicates["self_reinforcement", ]) /
        sqrt(N_networks),
      n_networks              = N_networks
    )
  })

  do.call(rbind, grid_summary)
}


#-----------------------------#
#-Running the analysis--------#
#-----------------------------#

# The default parameters appear once in every parameter, so the default
# case is simulated a single time and reused.
cat("Simulating the default parameters.\n")
default_summary <- summarise_parameter_set(default_parameters)

sensitivity_summary <- lapply(seq_len(nrow(sensitivity_cases)), function(i) {

  case <- sensitivity_cases[i, ]

  if (case$level == "default") {

    case_summary <- default_summary

  } else {

    cat("Simulating ", case$parameter, " = ", case$value, ".\n", sep="")

    # Change a single parameter relative to the main analyses
    parameters <- default_parameters

    if (case$parameter == "herbivore_scenario") {
      parameters[[case$parameter]] <- case$value
    } else {
      parameters[[case$parameter]] <- as.numeric(case$value)
    }

    case_summary <- summarise_parameter_set(parameters)
  }

  cbind(case, case_summary, row.names=NULL)
})

sensitivity_summary <- do.call(rbind, sensitivity_summary)

saveRDS(
  sensitivity_summary,
  here("outputs", "sensitivity_parameters.rds")
)


#-----------------------------#
#-Summary of the two results--#
#-----------------------------#

# Result 1: compound richness at which preference for crops and crop
# self-reinforcement are lowest, without chemical overlap.
richness_result <- sensitivity_summary |>
  filter(n_cross == 0L) |>
  group_by(parameter, value) |>
  summarise(
    preference_no_compounds   = crop_preference_mean[k == min(k)],
    preference_lowest         = min(crop_preference_mean),
    k_lowest_preference       = k[which.min(crop_preference_mean)],
    preference_all_compounds  = crop_preference_mean[k == max(k)],
    k_lowest_reinforcement    = k[which.min(self_reinforcement_mean)],
    .groups="drop"
  )

# Result 2: effect of chemical overlap on the preference for crops,
# averaged across levels of compound richness.
overlap_result <- sensitivity_summary |>
  group_by(parameter, value, k) |>
  summarise(
    overlap_effect = crop_preference_mean[n_cross == 3L] -
      crop_preference_mean[n_cross == 0L],
    .groups="drop"
  ) |>
  group_by(parameter, value) |>
  summarise(
    overlap_effect_mean = mean(overlap_effect),
    overlap_effect_min  = min(overlap_effect),
    overlap_effect_max  = max(overlap_effect),
    .groups="drop"
  )

cat("\nCompound richness with the lowest preference for crops and the",
    "lowest crop self-reinforcement\n")
print(
  as.data.frame(richness_result |>
                  mutate(across(where(is.double), \(x) round(x, 3)))),
  row.names=FALSE
)

cat("\nEffect of chemical overlap on the preference for crops\n")
print(
  as.data.frame(overlap_result |>
                  mutate(across(where(is.double), \(x) round(x, 3)))),
  row.names=FALSE
)

cat("\nDone.\n")
cat("  outputs/sensitivity_parameters.rds\n")
