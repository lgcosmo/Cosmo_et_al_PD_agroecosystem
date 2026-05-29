#----------------------------------------------------------#
#-stationary_distributions.R-------------------------------#
#----------------------------------------------------------#
#
# Compute stationary distributions for every landscape, network, and
# herbivore combination. Each stationary distribution gives the
# long-term herbivore pressure, pi_h(i), of herbivore h in cell i after
# chemical suitability and local movement have been combined in the
# transition matrix.


#-----------------------------#
#-Stationary distributions----#
#-----------------------------#

# Compute stationary distributions for all landscape x network x
# herbivore combinations.
#
# Arguments:
#   transition_matrices_nested_list - nested list from
#     transition_matrices(); structure:
#     [[landscape]][[network]][[herbivore]]
#   landscapes_list - list of L x L landscape matrices
#
# Returns a list with:
#   visit_frequency_matrices - nested list of L x L matrices storing
#                              pi_h(i) for each herbivore
#   results_dataframes       - nested list of per-cell pressure tables
stationary_distributions <- function(transition_matrices_nested_list,
                                     landscapes_list) {

  all_visit_freq_matrices <- list()
  all_results_dfs         <- list()

  for (l_idx in seq_along(transition_matrices_nested_list)) {

    landscape <- landscapes_list[[l_idx]]
    L         <- nrow(landscape)
    n_cells   <- L * L

    networks_for_landscape <- transition_matrices_nested_list[[l_idx]]

    visit_freq_for_landscape <- list()
    dfs_for_landscape        <- list()

    for (n_idx in seq_along(networks_for_landscape)) {

      herb_matrices   <- networks_for_landscape[[n_idx]]
      herbivore_names <- names(herb_matrices)

      visit_freq_for_network <- list()
      df_for_network         <- data.frame()

      for (h_idx in seq_along(herb_matrices)) {

        herbivore_name <- herbivore_names[h_idx]
        T_matrix       <- herb_matrices[[h_idx]]

        # The stationary distribution is the realized herbivore
        # pressure of one herbivore across all cells in this landscape.
        stationary_dist <- get_stationary(T_matrix)

        visit_freq_matrix <- matrix(
          stationary_dist,
          nrow=L,
          ncol=L,
          byrow=TRUE
        )

        visit_freq_for_network[[herbivore_name]] <- visit_freq_matrix

        # Store herbivore pressure at the cell level. Plant-level and
        # category-level summaries are built later by summing these
        # cell probabilities over plant identities.
        herb_df <- data.frame(
          landscape_id              = l_idx,
          network_id                = n_idx,
          site_id                   = seq_len(n_cells),
          plant_id                  = as.vector(t(landscape)),
          herbivore_species         = herbivore_name,
          long_term_visit_frequency = stationary_dist
        )

        df_for_network <- rbind(df_for_network, herb_df)
      }

      df_for_network <- df_for_network[
        order(df_for_network$landscape_id,
              df_for_network$network_id,
              df_for_network$herbivore_species,
              df_for_network$site_id),
      ]

      visit_freq_for_landscape[[n_idx]] <- visit_freq_for_network
      dfs_for_landscape[[n_idx]]        <- df_for_network
    }

    all_visit_freq_matrices[[l_idx]] <- visit_freq_for_landscape
    all_results_dfs[[l_idx]]         <- dfs_for_landscape
  }

  return(list(
    visit_frequency_matrices = all_visit_freq_matrices,
    results_dataframes       = all_results_dfs
  ))
}
