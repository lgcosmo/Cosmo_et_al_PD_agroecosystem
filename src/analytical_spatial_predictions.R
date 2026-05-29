#----------------------------------------------------------#
#-analytical_spatial_predictions.R-------------------------#
#----------------------------------------------------------#
#
# Helper functions for testing the analytical decomposition of
# herbivore pressure implied by the local movement rule. The functions
# follow the plant indirect effects notation used in the Methods:
#
#   G_pq    - neutral spatial exposure of focal plant p to
#             neighboring plant q
#   M*_pq   - interaction-network component of the indirect effect
#             between plants p and q before spatial arrangement filters it
#   E_pq    - full contribution of q to herbivore
#             pressure on p,
#             E_pq = G_pq (M*_pq - 1)
#
# Inputs are landscape matrices and suitability matrices
# already used elsewhere in the project.
#
# Outputs:
#   - cell-level analytical herbivore-pressure components
#   - spatial plant x plant exposure matrix G
#   - plant-level pressure decompositions built from W = exp(S)
#   - plant x plant indirect-effect terms after herbivore-specific
#     normalization
#
# Requires: neighborhood lists supplied by grid_neighbourhoods.R.


#-----------------------------#
#-Cell-level predictions------#
#-----------------------------#

# Compute the exact cell-level analytical predictions for one
# herbivore on one landscape.
#
# The three herbivore-pressure layers are:
#   spatial_only - "null" spatial exposure pi0
#   direct_only  - normalize(pi0 * W_focal)
#   full         - normalize(pi0 * W_focal * mean(W_neighbourhood))
#
# Arguments:
#   landscape      - L x L integer matrix of plant IDs
#   suitability    - numeric vector of signed herbivore suitability
#                    values for the plant species
#   neutral_cells  - neutral movement baseline from
#                    compute_neutral_cell_visitation()
#   neighbourhoods - list from get_local_neighbourhoods()
#
# Returns a data frame with one row per cell and all analytical
# components needed for validation.
predict_cell_pressure <- function(landscape, suitability,
                                  neutral_cells, neighbourhoods) {

  L           <- nrow(landscape)
  n_cells     <- L * L
  plant_by_id <- as.vector(t(landscape))

  neutral_cells <- neutral_cells[match(seq_len(n_cells),
                                       neutral_cells$site_id), ]

  # Movement uses exponentiated suitability rather than the
  # score itself.
  W <- exp(suitability)

  focal_weight <- W[plant_by_id]

  neighbourhood_mean_weight <- vapply(seq_len(n_cells), function(i) {
    mean(W[plant_by_id[neighbourhoods[[i]]]])
  }, numeric(1))

  visitation_spatial <- neutral_cells$neutral_cell_visit
  visitation_direct  <- visitation_spatial * focal_weight
  visitation_full_unnormalised <- visitation_direct *
    neighbourhood_mean_weight
  normalization_constant <- sum(visitation_full_unnormalised)
  visitation_full <- visitation_full_unnormalised /
    normalization_constant

  visitation_direct <- visitation_direct / sum(visitation_direct)

  results_df <- data.frame(
    site_id = seq_len(n_cells),
    row = neutral_cells$row,
    col = neutral_cells$col,
    plant_id = plant_by_id,
    neutral_visit = visitation_spatial,
    focal_weight = focal_weight,
    neighbourhood_mean_weight = neighbourhood_mean_weight,
    normalization_constant = normalization_constant,
    visitation_spatial = visitation_spatial,
    visitation_direct = visitation_direct,
    visitation_full = visitation_full,
    predicted_log_relative_visit =
      log(focal_weight) +
      log(neighbourhood_mean_weight) -
      log(normalization_constant)
  )

  return(results_df)
}


#--------------------#
#-Spatial matrix-----#
#--------------------#

# Compute the plant x plant spatial matrix G.
#
# Entry G[p, q] measures how much neutral herbivore pressure on focal
# plant p occurs in local neighborhoods containing plant q. The rows
# therefore describe focal plants that experience pressure, whereas the
# columns describe neighboring plants that contribute to the local
# environment.
#
# Arguments:
#   landscape      - L x L integer matrix of plant IDs
#   neutral_cells  - neutral movement baseline
#   neighbourhoods - local neighborhood list
#
# Returns a plant x plant matrix with non-negative entries.
compute_spatial_plant_matrix <- function(landscape, neutral_cells,
                                         neighbourhoods) {

  L           <- nrow(landscape)
  n_cells     <- L * L
  plant_by_id <- as.vector(t(landscape))
  n_plants    <- max(plant_by_id)

  neutral_cells <- neutral_cells[match(seq_len(n_cells),
                                       neutral_cells$site_id), ]

  G <- matrix(0, nrow=n_plants, ncol=n_plants)

  for (i in seq_len(n_cells)) {

    focal_plant <- plant_by_id[i]

    neighbour_counts <- tabulate(
      plant_by_id[neighbourhoods[[i]]],
      nbins=n_plants
    )

    neighbour_proportions <- neighbour_counts / length(neighbourhoods[[i]])

    G[focal_plant, ] <- G[focal_plant, ] +
      neutral_cells$neutral_cell_visit[i] * neighbour_proportions
  }

  return(G)
}


#-----------------------------#
#-Plant-level predictions-----#
#-----------------------------#

# Predict plant-level herbivore pressure from the spatial
# matrix G and the suitability matrix W = exp(S).
#
# The herbivore-specific prediction is exact:
#
#   V_hp = sum_q G_pq W_hp W_hq / Z_h
#
# where Z_h normalizes herbivore pressure for herbivore h. The same
# expression can be written as:
#
#   V_hp = W_hp * Omega_hp / Z_h
#
# where Omega_hp = sum_q G_pq W_hq is the suitability of the
# neighborhood around focal plant p after weighting by spatial
# exposure.
#
# Arguments:
#   landscape      - L x L integer matrix of plant IDs
#   S              - herbivore x plant suitability matrix
#   neutral_cells  - neutral movement baseline
#   neighbourhoods - local neighborhood list
#
# Returns a list containing G, W, plant-level neutral pressure,
# neighborhood terms, normalizing constants, exact herbivore-level
# plant pressure, and the plant x plant indirect-effect numerator
# before averaging across herbivores.
predict_plant_pressure <- function(landscape, S, neutral_cells,
                                   neighbourhoods) {

  W <- exp(S)
  G <- compute_spatial_plant_matrix(
    landscape      = landscape,
    neutral_cells  = neutral_cells,
    neighbourhoods = neighbourhoods
  )

  V_exact <- matrix(
    0,
    nrow=nrow(W),
    ncol=ncol(W),
    dimnames=dimnames(W)
  )

  Omega_hp <- matrix(
    0,
    nrow=nrow(W),
    ncol=ncol(W),
    dimnames=dimnames(W)
  )

  Z_h <- numeric(nrow(W))

  for (h in seq_len(nrow(W))) {

    # The plant-level neighborhood term averages the chemical
    # neighborhood over all cells occupied by each focal plant.
    Omega_hp[h, ] <- as.numeric(G %*% W[h, ])

    unnormalised_visits <- W[h, ] * Omega_hp[h, ]

    Z_h[h] <- sum(unnormalised_visits)
    V_exact[h, ] <- unnormalised_visits / Z_h[h]
  }

  plant_by_id <- as.vector(t(landscape))

  neutral_plant_visit <- tapply(
    neutral_cells$neutral_cell_visit,
    factor(plant_by_id, levels=seq_len(ncol(W))),
    sum
  )

  # M_weighted stores W' diag(1 / Z_h) W. Dividing by the number
  # of herbivores gives M*, the plant-plant indirect-effect matrix
  # before spatial exposure is applied.
  M_weighted <- t(W) %*% diag(1 / Z_h) %*% W
  plant_mean_exact <- rowSums(G * M_weighted) / nrow(W)

  return(list(
    G = G,
    W = W,
    neutral_plant_visit = as.numeric(neutral_plant_visit),
    Omega_hp = Omega_hp,
    Z_h = Z_h,
    V_exact = V_exact,
    M_weighted = M_weighted,
    plant_mean_exact = plant_mean_exact
  ))
}


#----------------------------#
#-Network + spatial effects--#
#----------------------------#

# Decompose mean plant-level herbivore pressure into the
# spatial baseline and the contribution of each neighboring plant
# species through plant indirect effects:
#
#   E_pq = G_pq (M*_pq - 1)
#
# where M* is the plant x plant indirect-effect matrix averaged over
# herbivores. Values of M*_pq above one mean that plant q indirectly
# increases herbivore pressure on plant p relative to neutral movement;
# values below one mean that q indirectly decreases pressure on p.
# Multiplying by G spatially "filters" this effect so it is expressed
# only where q occurs in the neighborhood of p.
#
# Summing E across neighboring species gives the net change in
# herbivore pressure on each focal plant species. Adding that change
# back to the null model reconstructs relative herbivore
# pressure:
#
#   Vbar_p / V0_p = 1 + sum_q E_pq / V0_p
#
# Arguments:
#   plant_prediction - output from predict_plant_pressure()
#
# Returns a list with M_star, the spatially filtered indirect-effect
# matrix E, the summed pressure change per focal plant, and the
# resulting relative plant pressure.
compute_realized_indirect_effects <- function(plant_prediction) {

  M_star <- plant_prediction$M_weighted / nrow(plant_prediction$W)

  E <- plant_prediction$G * (M_star - 1)

  excess_visit <- rowSums(E)

  relative_plant_visit <- 1 +
    excess_visit / plant_prediction$neutral_plant_visit

  return(list(
    M_star = M_star,
    E = E,
    excess_visit = excess_visit,
    relative_plant_visit = relative_plant_visit
  ))
}

# Alias retained for scripts that still request E through the earlier
# helper name.
compute_pairwise_excess_terms <- function(plant_prediction) {
  compute_realized_indirect_effects(plant_prediction)
}

# Alias retained for scripts that still call the cell-level helper by
# the earlier visitation name.
predict_cell_visitation <- function(landscape, suitability,
                                    neutral_cells, neighbourhoods) {
  predict_cell_pressure(
    landscape      = landscape,
    suitability    = suitability,
    neutral_cells  = neutral_cells,
    neighbourhoods = neighbourhoods
  )
}

# Alias retained for scripts that still call the plant-level helper by
# the earlier visitation name.
predict_plant_visitation <- function(landscape, S, neutral_cells,
                                     neighbourhoods) {
  predict_plant_pressure(
    landscape      = landscape,
    S              = S,
    neutral_cells  = neutral_cells,
    neighbourhoods = neighbourhoods
  )
}
