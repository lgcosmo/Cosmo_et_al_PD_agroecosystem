#----------------------------------------------------------#
#-grid_neighbourhoods.R------------------------------------#
#----------------------------------------------------------#
#
# Shared helpers for indexing the square landscape grid and listing
# the valid local movement destinations from every cell. The same
# neighborhood rule is used by the numerical Markov-chain dynamics
# and by the analytical spatial decomposition.
#
# Input  : square-grid dimensions
# Output : site-ID helpers and local neighborhood lists


#-----------------------------#
#-Grid indexing---------------#
#-----------------------------#

# Convert one row-column coordinate into the site ID used throughout
# the simulation outputs.
#
# Arguments:
#   row - row index
#   col - column index
#   L   - side length of the square grid
#
# Returns one integer site ID.
cell_id_from_row_col <- function(row, col, L) {
  return((row - 1L) * L + col)
}


#-----------------------------#
#-Local neighborhoods---------#
#-----------------------------#

# List the valid local destinations for every cell in an L x L
# landscape. Each neighborhood contains the focal cell itself plus
# its orthogonal neighbors in the movement order used by the Markov
# chain: stay, up, down, left, right.
#
# Arguments:
#   L - side length of the square grid
#
# Returns a list with one integer vector of site IDs per cell.
get_local_neighbourhoods <- function(L) {

  neighbourhoods <- vector("list", length=L * L)

  for (r in seq_len(L)) {
    for (c in seq_len(L)) {

      site_id <- cell_id_from_row_col(r, c, L)

      neighbours <- c(site_id)

      if (r > 1L)
        neighbours <- c(neighbours, cell_id_from_row_col(r - 1L, c, L))
      if (r < L)
        neighbours <- c(neighbours, cell_id_from_row_col(r + 1L, c, L))
      if (c > 1L)
        neighbours <- c(neighbours, cell_id_from_row_col(r, c - 1L, L))
      if (c < L)
        neighbours <- c(neighbours, cell_id_from_row_col(r, c + 1L, L))

      neighbourhoods[[site_id]] <- neighbours
    }
  }

  return(neighbourhoods)
}
