#----------------------------------------------------------#
#-define_compound_classes.R--------------------------------#
#----------------------------------------------------------#
#
# Partitions the compound pool into two biologically motivated
# classes: crop-associated compounds and generalist compounds.
# Used by gen_C_matrix.R and gen_H_matrix.R to assign compound
# profiles to plants and herbivore responses, respectively.
#
# Compound index layout:
#   1 ... n_crops         : crop-associated compounds
#   n_crops+1 ... n_total : generalist compounds

# Null-coalescing operator
`%||%` <- function(x, y) if (is.null(x)) y else x


#-----------------------------#
#-Compound class structure----#
#-----------------------------#

# Define the compound class structure from a vector of plant roles.
# Each crop plant owns one unique crop-associated compound. Non-crop
# plants can draw from this pool (controlled by n_cross in
# gen_C_matrix.R).
#
# The default pool of 6 generalist compounds represents broadly
# distributed compounds that can occur across plant types, in contrast
# to the taxon-specific crop compounds. All generalist compounds are
# treated identically here; herbivore responses to them are weak and
# unstructured (see gen_H_matrix.R).
#
# Arguments:
#   plant_roles  - character vector of plant roles in the community
#   n_generalist - number of generalist compounds (default 6)
#
# Returns a list with crop_specific_idx, generalist_idx, n_crops,
# n_generalist, and n_total.

define_compound_classes <- function(plant_roles, n_generalist=6L) {

  crop_labels    <- make_role_labels(plant_roles)[plant_roles == "crop"]
  n_crops        <- length(crop_labels)
  n_total        <- n_crops + n_generalist

  crop_specific_idx <- setNames(seq_len(n_crops), crop_labels)
  generalist_idx    <- seq(n_crops + 1L, n_total)

  list(
    crop_specific_idx = crop_specific_idx,
    generalist_idx    = generalist_idx,
    n_crops           = n_crops,
    n_generalist      = n_generalist,
    n_total           = n_total
  )
}


#-----------------------------#
#-Helper: unique role labels--#
#-----------------------------#

# Generate unique labels for each plant by appending a counter
# to its role (e.g., "crop_1", "crop_2", "companion_1").
# Shared across gen_C_matrix.R and gen_H_matrix.R.

make_role_labels <- function(plant_roles) {
  counters <- list()
  labels   <- character(length(plant_roles))
  for (i in seq_along(plant_roles)) {
    role             <- plant_roles[i]
    counters[[role]] <- (counters[[role]] %||% 0L) + 1L
    labels[i]        <- paste0(role, "_", counters[[role]])
  }
  labels
}
