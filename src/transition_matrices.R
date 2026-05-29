#----------------------------------------------------------#
#-transition_matrices.R - Markov chain transitions---------#
#----------------------------------------------------------#
#
# Builds sparse Markov chain transition matrices encoding herbivore
# movement probabilities between grid cells. Each herbivore moves to
# an orthogonal neighbor, or stays in the current cell, with
# probabilities proportional to W_hj = exp(S_hj), where S_hj is the
# suitability of the plant occupying destination cell j.
#
# These transition matrices are the numerical counterpart of the
# movement rule used in the analytical decomposition. They determine
# the stationary herbivore pressure on cells before any plant-level
# summaries or indirect-effect decompositions are computed.
#
# Requires: get_local_neighbourhoods() from grid_neighbourhoods.R.


#-----------------------------#
#-Build transition matrices---#
#-----------------------------#

# Create transition matrices for every combination of landscape
# and network. Each matrix gives movement probabilities for one
# herbivore species on one landscape.
#
# Arguments:
#   landscapes_list - list of L x L landscape matrices
#   networks_list   - list of signed herbivore x plant suitability
#                     matrices (S)
#
# Returns a nested list: output[[landscape]][[network]][[herbivore]]

transition_matrices <- function(landscapes_list, networks_list) {

  all_results <- list()

  for (l_idx in seq_along(landscapes_list)) {

    landscape <- landscapes_list[[l_idx]]
    cat(paste("Processing Landscape #", l_idx, "...\n"))

    L              <- nrow(landscape)
    n_cells        <- L * L
    plant_by_site  <- as.vector(t(landscape))
    neighbourhoods <- get_local_neighbourhoods(L)

    landscape_results <- list()

    for (n_idx in seq_along(networks_list)) {

      S            <- networks_list[[n_idx]]
      n_herbivores <- nrow(S)

      herbivore_matrices <- list()

      for (h in seq_len(n_herbivores)) {
        row_indices <- c()
        col_indices <- c()
        prob_values <- c()

        for (current in seq_len(n_cells)) {

          # Movement destinations follow the shared local-neighborhood
          # rule: the focal cell plus orthogonal neighboring cells.
          possible_moves <- neighbourhoods[[current]]

          # Convert signed suitability into positive movement weights,
          # W = exp(S), and normalize them over the local neighborhood.
          scores <- S[h, plant_by_site[possible_moves]]
          probs <- exp(scores) / sum(exp(scores))

          row_indices <- c(row_indices,
                           rep(current, length(possible_moves)))
          col_indices <- c(col_indices, possible_moves)
          prob_values <- c(prob_values, probs)
        }

        T_mat <- Matrix::sparseMatrix(
          i=row_indices,
          j=col_indices,
          x=prob_values,
          dims=c(n_cells, n_cells)
        )
        herbivore_matrices[[h]] <- T_mat
        names(herbivore_matrices)[h] <- rownames(S)[h]
      }

      landscape_results[[n_idx]] <- herbivore_matrices
    }

    all_results[[l_idx]] <- landscape_results
  }

  cat("Processing complete.\n")
  all_results
}
