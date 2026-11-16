#----------------------------------------------------------#
#-table_1_spatial_arrangements.R---------------------------#
#----------------------------------------------------------#
#
# Table 1. Describe the neighborhood of crop plants in each of the six
# structured spatial arrangements.
#
# The spatial unit of the model is the plant. Each cell holds one plant
# and herbivores move between adjacent plants, so the descriptors are
# expressed in numbers of plants:
#
#   - proportion of the plants of the field that are non-crop plants
#   - proportion of the plants adjacent to a crop plant that belong to
#     the same crop species, to another crop species, or to a non-crop
#     species
#   - distance from a crop plant to the nearest non-crop plant, in steps
#     between adjacent plants
#
# The last two descriptors are means across crop plants, and are saved
# with their standard errors across the crop plants of a landscape.
#
# Input  : src/create_landscape.R
# Output : outputs/table_1_spatial_arrangements.rds

library(here)
library(dplyr)

source(here("src", "project_settings.R"))
source(here("src", "create_landscape.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("outputs"), showWarnings=FALSE, recursive=TRUE)

set.seed(42)

L            <- landscape_size
N_landscapes <- 30L
crop_ids     <- which(plant_roles == "crop")

# Structured arrangements in the order of Figure 1
arrangement_labels <- c(
  diversified_border_random =
    "Diversified border with random crop placement",
  diversified_border =
    "Diversified border with crop blocks",
  blocks_diversified_streets =
    "Crop blocks with diversified alleys",
  intercrop_diversified_border =
    "Intercrop with diversified border",
  intercrop_diversified_streets =
    "Intercrop with diversified alleys",
  intercrop_push_pull_diversified_streets =
    "Intercrop border with diversified alleys"
)


#-----------------------------#
#-Neighborhood descriptors----#
#-----------------------------#

# Plant IDs of the cells adjacent to every cell in one direction. Cells
# outside the grid are NA, so edge plants have fewer adjacent plants.
#
# Arguments:
#   landscape - L x L integer matrix of plant IDs
#   d_row     - row offset of the adjacent cell (-1, 0, or 1)
#   d_col     - column offset of the adjacent cell (-1, 0, or 1)
#
# Returns an L x L matrix of plant IDs.
adjacent_plants <- function(landscape, d_row, d_col) {

  n        <- nrow(landscape)
  adjacent <- matrix(NA_integer_, n, n)

  rows <- seq_len(n)
  cols <- seq_len(n)

  rows_in <- rows[rows + d_row >= 1 & rows + d_row <= n]
  cols_in <- cols[cols + d_col >= 1 & cols + d_col <= n]

  adjacent[rows_in, cols_in] <- landscape[rows_in + d_row, cols_in + d_col]

  return(adjacent)
}

# Standard error of the mean of a numeric vector.
standard_error <- function(x) {
  return(sd(x) / sqrt(length(x)))
}

# Describe the neighborhood of the crop plants of one landscape.
#
# Arguments:
#   landscape - L x L integer matrix of plant IDs
#
# Returns a named numeric vector with the proportion of non-crop plants
# in the field, and with the mean and standard error, across the crop
# plants of the landscape, of the composition of their adjacent plants
# and of their distance to the nearest non-crop plant.
describe_crop_neighbourhood <- function(landscape) {

  is_crop <- matrix(landscape %in% crop_ids, nrow(landscape))

  # The four orthogonally adjacent cells are the ones that a herbivore
  # can reach in one movement step
  adjacent <- list(
    adjacent_plants(landscape, -1L, 0L),
    adjacent_plants(landscape, 1L, 0L),
    adjacent_plants(landscape, 0L, -1L),
    adjacent_plants(landscape, 0L, 1L)
  )

  # Count, for every plant and across the four directions, the adjacent
  # plants of the same species, of another crop species, and the
  # adjacent non-crop plants
  n_adjacent <- n_same <- n_other_crop <- n_noncrop <-
    matrix(0, nrow(landscape), ncol(landscape))

  for (adjacent_ids in adjacent) {

    is_adjacent      <- !is.na(adjacent_ids)
    adjacent_is_crop <- matrix(adjacent_ids %in% crop_ids, nrow(landscape))

    n_adjacent   <- n_adjacent + is_adjacent
    n_same       <- n_same + (is_adjacent & adjacent_ids == landscape)
    n_other_crop <- n_other_crop +
      (is_adjacent & adjacent_is_crop & adjacent_ids != landscape)
    n_noncrop    <- n_noncrop + (is_adjacent & !adjacent_is_crop)
  }

  # Composition of the plants adjacent to each crop plant
  same_crop  <- n_same[is_crop] / n_adjacent[is_crop]
  other_crop <- n_other_crop[is_crop] / n_adjacent[is_crop]
  noncrop    <- n_noncrop[is_crop] / n_adjacent[is_crop]

  # Distance from each crop plant to the nearest non-crop plant, counted
  # as the number of steps between adjacent plants
  crop_cells    <- which(is_crop, arr.ind=TRUE)
  noncrop_cells <- which(!is_crop, arr.ind=TRUE)

  distance_noncrop <- apply(crop_cells, 1, function(cell) {
    min(abs(noncrop_cells[, 1] - cell[1]) +
          abs(noncrop_cells[, 2] - cell[2]))
  })

  neighbourhood <- c(
    noncrop_plants         = mean(!is_crop),
    n_crop_plants          = sum(is_crop),
    adjacent_same_crop     = mean(same_crop),
    adjacent_same_crop_se  = standard_error(same_crop),
    adjacent_other_crop    = mean(other_crop),
    adjacent_other_crop_se = standard_error(other_crop),
    adjacent_noncrop       = mean(noncrop),
    adjacent_noncrop_se    = standard_error(noncrop),
    distance_noncrop       = mean(distance_noncrop),
    distance_noncrop_se    = standard_error(distance_noncrop)
  )

  return(neighbourhood)
}

# Descriptors of each arrangement. Means and standard errors are computed
# across the crop plants of each landscape, and then averaged across
# replicate landscapes
neighbourhood_table <- lapply(names(arrangement_labels), function(arrangement) {

  landscapes <- generate_landscape(
    N_landscapes = N_landscapes,
    proportions  = plant_proportions,
    L            = L,
    arrangement  = arrangement,
    border_width = 2L
  )

  descriptors <- rowMeans(sapply(landscapes, describe_crop_neighbourhood))

  data.frame(
    arrangement       = arrangement,
    arrangement_label = unname(arrangement_labels[arrangement]),
    t(descriptors),
    stringsAsFactors=FALSE
  )
})

neighbourhood_table <- do.call(rbind, neighbourhood_table)

saveRDS(
  neighbourhood_table,
  here("outputs", "table_1_spatial_arrangements.rds")
)


#-----------------------------#
#-Printing the table----------#
#-----------------------------#

table_print <- neighbourhood_table |>
  transmute(
    arrangement = arrangement_label,
    noncrop_plants      = round(100 * noncrop_plants),
    n_crop_plants       = round(n_crop_plants),
    adjacent_same_crop  = sprintf(
      "%.1f +/- %.1f",
      100 * adjacent_same_crop, 100 * adjacent_same_crop_se
    ),
    adjacent_other_crop = sprintf(
      "%.1f +/- %.1f",
      100 * adjacent_other_crop, 100 * adjacent_other_crop_se
    ),
    adjacent_noncrop    = sprintf(
      "%.1f +/- %.1f",
      100 * adjacent_noncrop, 100 * adjacent_noncrop_se
    ),
    distance_noncrop    = sprintf(
      "%.2f +/- %.2f",
      distance_noncrop, distance_noncrop_se
    )
  )

cat("Table 1. Proportions are percentages; distance is in plants.\n")
cat("Adjacent plants and distance are means +/- SE across crop plants.\n")
options(width=250)
print(table_print, row.names=FALSE)

cat("\nTable saved to outputs/table_1_spatial_arrangements.rds\n")
