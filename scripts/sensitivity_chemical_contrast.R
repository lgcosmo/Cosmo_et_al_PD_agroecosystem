#----------------------------------------------------------#
#-sensitivity_chemical_contrast.R--------------------------#
#----------------------------------------------------------#
#
# Sensitivity analysis that tests the mechanism of chemical contrast.
#
# In the main analyses, herbivore preference for crops and crop
# self-reinforcement are lowest when non-crop plants have intermediate
# compound richness, and increase again when non-crop plants produce
# all generalist compounds. The mechanism behind this U-shaped pattern
# is the chemical contrast among non-crop plants. Herbivores choose
# plants based on their relative chemical suitability, so non-crop
# plants draw herbivores away from crops only when herbivores can
# distinguish among them. Non-crop plants that produce few compounds,
# or that produce all the compounds of the pool, are indistinguishable
# to herbivores, although for different reasons.
#
# The script tests this mechanism in two steps:
#
#   1. It follows the herbivore preference network along the full
#      gradient of compound richness of non-crop plants (k), when
#      non-crop plants produce no crop-associated compounds
#      (n_cross = 0).
#
#   2. It repeats the analysis with a pool of 12 generalist compounds
#      instead of 6. If chemical contrast drives the pattern, the same
#      U-shaped pattern should emerge with the larger pool.
#
# Input  : src/*.R source files that generate the C and H matrices
# Output : outputs/sensitivity_chemical_contrast.rds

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

# Replicate networks per level of compound richness. Single networks
# contain six herbivores and vary widely, so the test uses more
# replicates than the main analyses to estimate the mean of each level.
N_networks <- 2000L

# Mixed herbivore assemblage, as in the main text
herbivore_types <- herbivore_scenarios$mixed
is_specialist   <- herbivore_types != "generalist"
noncrop_ids     <- which(plant_roles != "crop")

# The two pools of generalist compounds. Crops keep the same expected
# number of generalist compounds (1.8) in both pools, so that the two
# pools differ only in the chemistry of non-crop plants.
pool_settings <- data.frame(
  pool         = c("Pool of 6 compounds", "Pool of 12 compounds"),
  n_generalist = c(6L, 12L),
  p_gen_crop   = c(0.3, 0.15),
  stringsAsFactors=FALSE
)


#-----------------------------#
#-Network diagnostics---------#
#-----------------------------#

# Generate one plant-herbivore network and summarise how herbivores
# perceive the non-crop plants and distribute their preferences.
#
# Arguments:
#   k            - generalist compounds per non-crop plant
#   n_generalist - size of the pool of generalist compounds
#   p_gen_crop   - probability a crop produces each generalist compound
#
# Returns a one-row data frame with:
#   contrast            - chemical contrast among non-crop plants,
#                         measured as the standard deviation of the
#                         suitability of the non-crop plants to each
#                         herbivore, averaged across herbivores
#   attracted           - proportion of herbivores attracted to at least
#                         one non-crop plant (positive suitability)
#   crop_preference     - mean preference of herbivores for crops
#   crop_pref_spec      - same, for specialist herbivores only
#   crop_pref_gen       - same, for generalist herbivores only
#   self_reinforcement  - mean crop self-reinforcement
#   noncrop_suitability - mean suitability of non-crop plants
#   attracted_per_plant - proportion of herbivores attracted to a
#                         single non-crop plant
#   repelled_per_plant  - proportion of herbivores repelled by a single
#                         non-crop plant
generate_contrast_diagnostics <- function(k, n_generalist, p_gen_crop) {

  compound_classes <- define_compound_classes(
    plant_roles,
    n_generalist=n_generalist
  )

  C <- generate_C_matrix(
    plant_roles=plant_roles,
    compound_classes=compound_classes,
    k=k,
    n_cross=0L,
    p_gen_crop=p_gen_crop
  )

  H <- generate_H_matrix(
    herbivore_types=herbivore_types,
    compound_classes=compound_classes,
    p_attract=0.8,
    p_repel=0.7,
    p_gen_respond=0.4
  )

  # Signed suitability network and herbivore preference network
  S <- H %*% t(C)
  P <- compute_herbivore_preference_network(S)

  # Suitability of the non-crop plants to each herbivore. Herbivores can
  # distinguish among non-crop plants only when these values differ.
  S_noncrop <- S[, noncrop_ids, drop=FALSE]

  diagnostics <- data.frame(
    contrast = mean(apply(S_noncrop, 1, sd)),
    attracted = mean(apply(S_noncrop, 1, function(s) any(s > 0))),
    crop_preference = compute_total_crop_preference(P, plant_roles),
    crop_pref_spec = compute_total_crop_preference(
      P[is_specialist, , drop=FALSE],
      plant_roles
    ),
    crop_pref_gen = compute_total_crop_preference(
      P[!is_specialist, , drop=FALSE],
      plant_roles
    ),
    self_reinforcement =
      compute_mean_crop_self_indirect_effect(P, plant_roles),
    noncrop_suitability = mean(S_noncrop),
    attracted_per_plant = mean(S_noncrop > 0),
    repelled_per_plant = mean(S_noncrop < 0),
    stringsAsFactors=FALSE
  )

  return(diagnostics)
}


#-----------------------------#
#-Richness gradient-----------#
#-----------------------------#

# For each pool, generate replicate networks at every level of compound
# richness of non-crop plants, from no generalist compounds to all the
# compounds of the pool.
contrast_replicates <- lapply(seq_len(nrow(pool_settings)), function(s) {

  setting <- pool_settings[s, ]

  cat("Generating networks for the ", tolower(setting$pool), ".\n", sep="")

  richness_levels <- lapply(0:setting$n_generalist, function(k) {

    replicates <- lapply(seq_len(N_networks), function(network_id) {
      generate_contrast_diagnostics(
        k=k,
        n_generalist=setting$n_generalist,
        p_gen_crop=setting$p_gen_crop
      )
    })

    replicates      <- do.call(rbind, replicates)
    replicates$k    <- k
    replicates$pool <- setting$pool

    return(replicates)
  })

  do.call(rbind, richness_levels)
})

contrast_replicates <- do.call(rbind, contrast_replicates)

# Mean of each diagnostic per pool and level of compound richness
contrast_summary <- contrast_replicates |>
  mutate(pool = factor(pool, levels=pool_settings$pool)) |>
  group_by(pool, k) |>
  summarise(
    across(c(contrast, attracted, crop_preference, crop_pref_spec,
             crop_pref_gen, self_reinforcement, noncrop_suitability,
             attracted_per_plant, repelled_per_plant),
           mean),
    n_networks = n(),
    .groups="drop"
  )

saveRDS(
  contrast_summary,
  here("outputs", "sensitivity_chemical_contrast.rds")
)

cat("\nMean diagnostics along the gradient of compound richness\n")
print(
  as.data.frame(contrast_summary |>
                  mutate(across(where(is.double), \(x) round(x, 3)))),
  row.names=FALSE
)

cat("\nDone.\n")
cat("  outputs/sensitivity_chemical_contrast.rds\n")
