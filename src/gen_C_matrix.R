#----------------------------------------------------------#
#-gen_C_matrix.R - Plant-compound matrix-------------------#
#----------------------------------------------------------#
#
# Generates a binary matrix C encoding which chemical compounds
# each plant produces. Uses the compound class structure from
# define_compound_classes.R.
#
# Assignment rules:
#   Crop plants:
#     - Own specific compound: always present
#     - Other crop-associated compounds: absent
#     - Generalist compounds: each produced with probability p_gen_crop
#
#   Non-crop plants (companion, spontaneous):
#     - Crop-associated compounds: draw n_cross uniformly from the pool
#     - Generalist compounds: draw k uniformly from the generalist pool
#
# Stochasticity enters through Bernoulli draws for crop generalists
# and through which specific compounds non-crop plants draw.


#-----------------------------#
#-Helper: compound labels-----#
#-----------------------------#

# Column labels for C and H matrices, matching the compound
# index layout from define_compound_classes.

make_compound_labels <- function(cc) {
  c(
    paste0("Specific_", names(cc$crop_specific_idx)),
    paste0("Generalist_", seq_len(cc$n_generalist))
  )
}


#-----------------------------#
#-Generate the C matrix------#
#-----------------------------#

# Build the plant x compound binary matrix.
#
# Arguments:
#   plant_roles      - character vector of plant roles
#   compound_classes - output of define_compound_classes()
#   k                - generalist compounds per non-crop plant (0 to n_generalist)
#   n_cross          - crop-associated compounds per non-crop plant (0 to n_crops)
#   p_gen_crop       - probability a crop produces each generalist compound
#
# Returns a binary integer matrix of dimensions n_plants x n_total.

generate_C_matrix <- function(plant_roles, compound_classes,
                               k, n_cross, p_gen_crop=0.3) {

  cc <- compound_classes

  if (k > cc$n_generalist)
    stop("k (", k, ") exceeds the generalist pool size (", cc$n_generalist, ").")
  if (n_cross > cc$n_crops)
    stop("n_cross (", n_cross, ") exceeds the number of crop-associated ",
         "compounds (", cc$n_crops, ").")

  n_plants <- length(plant_roles)
  C        <- matrix(0L, nrow=n_plants, ncol=cc$n_total)
  rownames(C) <- make_role_labels(plant_roles)
  colnames(C) <- make_compound_labels(cc)

  all_labels <- make_role_labels(plant_roles)

  for (i in seq_len(n_plants)) {
    role  <- plant_roles[i]
    label <- all_labels[i]

    if (role == "crop") {
      # Own specific compound is always present
      C[i, cc$crop_specific_idx[label]] <- 1L

      # Each generalist compound produced independently with p_gen_crop
      for (g in cc$generalist_idx)
        C[i, g] <- as.integer(runif(1L) < p_gen_crop)

    } else {
      # Draw n_cross crop-associated compounds uniformly
      if (n_cross > 0L)
        C[i, sample(cc$crop_specific_idx, n_cross, replace=FALSE)] <- 1L

      # Draw k generalist compounds uniformly
      if (k > 0L)
        C[i, sample(cc$generalist_idx, k, replace=FALSE)] <- 1L
    }
  }

  C
}
