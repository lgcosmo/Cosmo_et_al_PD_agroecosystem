#----------------------------------------------------------#
#-neutral_movement_baseline.R------------------------------#
#----------------------------------------------------------#
#
# Compute the stationary distribution expected when movement
# probabilities are equal among the current cell and all orthogonal
# neighboring cells. This is the no-chemistry baseline for herbivore
# pressure under the movement rule used in the simulations.
#
# Arguments:
#   L - side length of the square grid
#
# Returns a data frame with one row per cell and the neutral expected
# herbivore pressure for that cell.

compute_neutral_cell_visitation <- function(L) {

  grid <- expand.grid(
    row = seq_len(L),
    col = seq_len(L)
  )

  grid <- grid[order(grid$row, grid$col), ]
  row.names(grid) <- NULL

  # Each cell includes the option to remain in place. Corners
  # therefore have degree 3, edge cells degree 4, and interior
  # cells degree 5.
  grid$movement_degree <- 1L +
    ifelse(grid$row > 1L, 1L, 0L) +
    ifelse(grid$row < L,  1L, 0L) +
    ifelse(grid$col > 1L, 1L, 0L) +
    ifelse(grid$col < L,  1L, 0L)

  grid$site_id <- ((grid$row - 1L) * L) + grid$col
  grid$neutral_cell_visit <- grid$movement_degree / sum(grid$movement_degree)

  grid <- grid[, c("site_id", "row", "col",
                   "movement_degree", "neutral_cell_visit")]

  return(grid)
}
