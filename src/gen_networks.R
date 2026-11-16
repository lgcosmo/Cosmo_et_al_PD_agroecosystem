#----------------------------------------------------------#
#-gen_networks.R - Network assembly------------------------#
#----------------------------------------------------------#
#
# Assembles N replicate plant-herbivore interaction networks
# using the two-class compound structure. Both C and H vary
# stochastically across replicates, generating a continuous
# distribution of chemical diversity values (H') within each
# (k, n_cross) scenario.
#
# Requires: define_compound_classes.R, gen_C_matrix.R, and
# gen_H_matrix.R to be sourced by the calling script.


#-----------------------------#
#-Generate replicate networks-#
#-----------------------------#

# Generate N replicate plant-herbivore networks for a given
# parameter combination. The suitability matrix S = H %*% t(C)
# encodes signed herbivore-plant interaction strengths.
#
# Arguments:
#   N_networks    - number of replicate networks
#   plant_roles   - character vector of plant roles
#   herbivore_types - character vector; crop labels for specialists,
#                     "generalist" for generalists
#   k             - generalist compounds per non-crop plant
#   n_cross       - crop-associated compounds per non-crop plant
#   p_attract     - prob of +1 specialist response to focal compound
#   p_repel       - prob of -1 specialist response to non-focal compounds
#   p_gen_crop    - prob a crop produces each generalist compound
#   p_gen_respond - prob of any nonzero generalist-compound response
#
# Returns a list with compound_classes, plant_compound_matrices,
# herbivore_compound_matrices, and plant_herbivore_networks.

generate_networks <- function(N_networks,
                                  plant_roles,
                                  herbivore_types,
                                  k,
                                  n_cross,
                                  p_attract,
                                  p_repel,
                                  p_gen_crop=0.3,
                                  p_gen_respond=0.4) {

  compound_classes <- define_compound_classes(plant_roles)

  replicates <- replicate(N_networks, {

    C <- generate_C_matrix(
      plant_roles=plant_roles,
      compound_classes=compound_classes,
      k=k,
      n_cross=n_cross,
      p_gen_crop=p_gen_crop
    )

    H <- generate_H_matrix(
      herbivore_types=herbivore_types,
      compound_classes=compound_classes,
      p_attract=p_attract,
      p_repel=p_repel,
      p_gen_respond=p_gen_respond
    )

    S <- H %*% t(C)

    list(C=C, H=H, S=S)

  }, simplify=FALSE)

  list(
    compound_classes            = compound_classes,
    plant_compound_matrices     = lapply(replicates, `[[`, "C"),
    herbivore_compound_matrices = lapply(replicates, `[[`, "H"),
    plant_herbivore_networks    = lapply(replicates, `[[`, "S")
  )
}
