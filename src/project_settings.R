#----------------------------------------------------------#
#-project_settings.R---------------------------------------#
#----------------------------------------------------------#
#
# Shared biological and simulation settings used across the active
# analysis scripts. These objects describe the project-wide defaults
# that should remain consistent between simulations, validation, and
# downstream figures.
#
# Input  : none
# Output : shared project settings and a canonical catalogue of the
#          focal chemistry scenarios used across analyses


#-----------------------------#
#-Community definition--------#
#-----------------------------#

# The active model uses three crop plants, one companion plant, and
# two spontaneous plants throughout all analyses.
plant_roles <- c(
  "crop", "crop", "crop",
  "companion",
  "spontaneous", "spontaneous"
)

plant_proportions <- c(
  crop_1        = 0.2500,
  crop_2        = 0.2500,
  crop_3        = 0.2500,
  companion_1   = 0.1250,
  spontaneous_1 = 0.0625,
  spontaneous_2 = 0.0625
)

herbivore_scenarios <- list(
  specialists_only = c("crop_1", "crop_1", "crop_2", "crop_2",
                       "crop_3", "crop_3"),
  generalist_only  = rep("generalist", 6),
  mixed            = c("crop_1", "crop_2", "crop_3",
                       "generalist", "generalist", "generalist")
)


#-----------------------------#
#-Spatial design--------------#
#-----------------------------#

# Structured spatial arrangements are currently defined for one
# landscape side length and reused across simulation scripts.
landscape_size <- 20L

all_arrangements <- c(
  "diversified_border_random",
  "diversified_border",
  "blocks_diversified_streets",
  "intercrop_diversified_border",
  "intercrop_diversified_streets",
  "intercrop_push_pull_diversified_streets",
  "random"
)


#-----------------------------#
#-Chemistry scenarios---------#
#-----------------------------#

# Canonical names for the focal chemistry contrasts reused across
# post-processing, mechanistic analyses, and figures. These are the
# same five chemistry scenarios shown in Figure 1. Individual scripts
# choose their own subsets and plotting order from this table.
chemistry_scenarios <- data.frame(
  scenario_id = c(
    "crop_specific_full_overlap",
    "intermediate_richness_high_overlap",
    "intermediate_richness_no_overlap",
    "high_richness_high_overlap",
    "high_richness_no_overlap"
  ),
  k = c(0L, 4L, 4L, 6L, 6L),
  n_cross = c(3L, 3L, 0L, 3L, 0L),
  scenario_name = c(
    "Crop-specific compounds only, full chemical overlap",
    "Intermediate chemical richness, high chemical overlap",
    "Intermediate chemical richness, no chemical overlap",
    "High chemical richness, high chemical overlap",
    "High chemical richness, no chemical overlap"
  ),
  stringsAsFactors=FALSE
)

# Main spatial figures and spatial post-processing use the Figure 1
# focal scenario set in this order.
focal_chemistry_scenario_ids <- chemistry_scenarios$scenario_id

# Return chemistry-scenario rows in the requested order. This keeps
# the biological coordinates in one place while allowing each script
# to decide which contrasts it needs.
#
# Arguments:
#   scenario_ids - character vector of scenario identifiers
#
# Returns the matching rows from chemistry_scenarios.
select_chemistry_scenarios <- function(scenario_ids) {

  idx <- match(scenario_ids, chemistry_scenarios$scenario_id)

  if (any(is.na(idx)))
    stop("Unknown chemistry scenario id: ",
         paste(scenario_ids[is.na(idx)], collapse=", "), ".")

  return(chemistry_scenarios[idx, ])
}
