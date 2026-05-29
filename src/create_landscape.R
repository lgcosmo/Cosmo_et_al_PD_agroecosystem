#----------------------------------------------------------#
#-create_landscape.R---------------------------------------#
#----------------------------------------------------------#
#
# Generate replicate L x L landscape matrices where plant species
# are assigned to cells according to a spatial arrangement. The
# "random" arrangement scatters all species according to the
# supplied proportions. Structured arrangements encode crop blocks,
# intercropped crop strips, diversified borders, and diversified
# alleys.
#
# Note on naming: the arrangement identifiers and internal variables
# use "streets" (e.g. blocks_diversified_streets, street_cols) for what
# the manuscript and figures call diversified "alleys". The identifiers
# are kept as-is because they appear in saved output filenames.
#
# Crop identities are randomised across blocks or crop-sequence
# phases so uneven geometries do not systematically favour one crop
# species. Diversified non-crop cells are filled with equal
# probabilities among all non-crop plants.
#
# Arguments:
#   N_landscapes - number of replicate landscapes to generate
#   proportions  - named numeric vector summing to 1; names are
#                  plant role labels (e.g. "crop_1", "companion_1")
#                  and their order defines the integer plant ID
#   L            - side length of the square grid; structured
#                  arrangements are defined for L = 20
#   arrangement  - spatial arrangement name (see match.arg below)
#   border_width - width of the diversified border (used by all
#                  border-based arrangements; defaults to 2)
#
# Returns a list of N integer matrices of dimension L x L, where
# each cell contains a plant ID.

generate_landscape <- function(N_landscapes, proportions, L,
                                  arrangement, border_width=NULL) {

  stopifnot(abs(sum(proportions) - 1) < 1e-6)

  arrangement <- match.arg(
    arrangement,
    choices=c("random",
              "diversified_border",
              "diversified_border_random",
              "blocks_diversified_streets",
              "intercrop_diversified_border",
              "intercrop_diversified_streets",
              "intercrop_push_pull_diversified_streets")
  )

  if (arrangement != "random" && L != 20L)
    stop("Structured spatial arrangements are currently defined for L = 20.")

  if (arrangement %in% c("diversified_border",
                         "diversified_border_random",
                         "intercrop_diversified_border") &&
      is.null(border_width))
    border_width <- 2L

  plant_ids  <- seq_along(proportions)
  plant_labs <- names(proportions)
  is_crop    <- grepl("^crop", plant_labs)

  crop_ids    <- plant_ids[is_crop]
  noncrop_ids <- plant_ids[!is_crop]

  if (length(crop_ids) != 3L)
    stop("Structured arrangements require exactly three crop plants.")

  if (length(noncrop_ids) < 1L)
    stop("Structured arrangements require at least one non-crop plant.")


  #-----------------------------#
  #-Cell-filling helpers--------#
  #-----------------------------#

  # Fill all diversified cells with equal probabilities among
  # non-crop plants. This removes abundance differences among
  # companion and spontaneous plants from the spatial template.
  fill_diversified_cells <- function(landscape, cells) {

    if (length(cells) == 0L)
      return(landscape)

    landscape[cells] <- sample(noncrop_ids, size=length(cells),
                               replace=TRUE)
    return(landscape)
  }

  # Block layouts first mark crop blocks by their cell indices,
  # then assign crop identities randomly to whole blocks
  fill_crop_blocks <- function(landscape, blocks) {

    block_crop_ids <- sample(crop_ids, size=length(blocks), replace=FALSE)

    for (i in seq_along(blocks))
      landscape[blocks[[i]]] <- block_crop_ids[i]

    return(landscape)
  }

  # Intercrop layouts use a repeated crop sequence. The starting
  # crop is randomised per replicate so partial sequences are
  # balanced in expectation across landscapes.
  fill_intercrop_columns <- function(landscape, rows, cols) {

    crop_sequence <- sample(crop_ids, size=length(crop_ids), replace=FALSE)

    for (j in seq_along(cols)) {
      crop_id <- crop_sequence[((j - 1L) %% length(crop_sequence)) + 1L]
      landscape[rows, cols[j]] <- crop_id
    }

    return(landscape)
  }


  #-----------------------------#
  #-Arrangement factories-------#
  #-----------------------------#

  # Diversified border with random crop identity in the interior
  make_diversified_border_random <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    border_rows <- c(seq_len(border_width),
                     seq(L - border_width + 1L, L))
    is_interior <- outer(!seq_len(L) %in% border_rows,
                         !seq_len(L) %in% border_rows,
                         FUN="&")

    landscape[which(is_interior)] <- sample(crop_ids,
                                            size=sum(is_interior),
                                            replace=TRUE)
    landscape <- fill_diversified_cells(landscape, which(!is_interior))

    return(landscape)
  }

  # Diversified border with three crop blocks in the interior
  make_diversified_border_crop_blocks <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    border_rows <- c(seq_len(border_width),
                     seq(L - border_width + 1L, L))
    is_interior <- outer(!seq_len(L) %in% border_rows,
                         !seq_len(L) %in% border_rows,
                         FUN="&")

    interior_rows <- which(!seq_len(L) %in% border_rows)
    interior_cols <- which(!seq_len(L) %in% border_rows)

    crop_blocks <- split(interior_cols, cut(seq_along(interior_cols),
                                            breaks=3L,
                                            labels=FALSE))
    crop_blocks <- lapply(crop_blocks, function(cols) {
      as.vector(row(landscape)[interior_rows, cols] +
                  (col(landscape)[interior_rows, cols] - 1L) * L)
    })

    landscape <- fill_crop_blocks(landscape, crop_blocks)
    landscape <- fill_diversified_cells(landscape, which(!is_interior))

    return(landscape)
  }

  # Three crop blocks separated by diversified alley columns
  make_blocks_diversified_streets <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    crop_cols <- list(1:5, 8:13, 16:20)
    street_cols <- setdiff(seq_len(L), unlist(crop_cols))

    crop_blocks <- lapply(crop_cols, function(cols) {
      as.vector(row(landscape)[, cols] +
                  (col(landscape)[, cols] - 1L) * L)
    })

    landscape <- fill_crop_blocks(landscape, crop_blocks)
    landscape <- fill_diversified_cells(landscape,
                                        as.vector(row(landscape)[, street_cols] +
                                                    (col(landscape)[, street_cols] - 1L) * L))

    return(landscape)
  }

  # Intercropped crop columns with diversified border
  make_intercrop_diversified_border <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    border_rows <- c(seq_len(border_width),
                     seq(L - border_width + 1L, L))
    interior_rows <- which(!seq_len(L) %in% border_rows)
    interior_cols <- which(!seq_len(L) %in% border_rows)

    is_interior <- outer(!seq_len(L) %in% border_rows,
                         !seq_len(L) %in% border_rows,
                         FUN="&")

    landscape <- fill_intercrop_columns(landscape,
                                        rows=interior_rows,
                                        cols=interior_cols)
    landscape <- fill_diversified_cells(landscape, which(!is_interior))

    return(landscape)
  }

  # Intercropped columns with diversified alleys every 3 columns
  make_intercrop_diversified_streets <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    # A clean 123 + diversified-street repeat fills 20 columns
    crop_cols <- rep(c(TRUE, TRUE, TRUE, FALSE), length.out=L)
    crop_cols <- which(crop_cols)
    street_cols <- setdiff(seq_len(L), crop_cols)

    landscape <- fill_intercrop_columns(landscape,
                                        rows=seq_len(L),
                                        cols=crop_cols)
    landscape <- fill_diversified_cells(landscape,
                                        as.vector(row(landscape)[, street_cols] +
                                                    (col(landscape)[, street_cols] - 1L) * L))

    return(landscape)
  }

  # Intercrop with a 1-cell diversified border and diversified alleys
  make_intercrop_push_pull_diversified_streets <- function() {

    landscape <- matrix(0L, nrow=L, ncol=L)

    border_width_internal <- 1L
    border_rows <- c(seq_len(border_width_internal),
                     seq(L - border_width_internal + 1L, L))
    border_cols <- border_rows

    interior_rows <- which(!seq_len(L) %in% border_rows)
    interior_cols <- which(!seq_len(L) %in% border_cols)

    crop_pattern <- rep(c(TRUE, TRUE, TRUE, FALSE),
                        length.out=length(interior_cols))
    crop_cols <- interior_cols[crop_pattern]
    street_cols <- interior_cols[!crop_pattern]

    landscape <- fill_intercrop_columns(landscape,
                                        rows=interior_rows,
                                        cols=crop_cols)

    noncrop_cells <- c(
      which(row(landscape) %in% border_rows | col(landscape) %in% border_cols),
      as.vector(row(landscape)[interior_rows, street_cols] +
                  (col(landscape)[interior_rows, street_cols] - 1L) * L)
    )

    landscape <- fill_diversified_cells(landscape, unique(noncrop_cells))

    return(landscape)
  }


  #-----------------------------#
  #-Replicate generation--------#
  #-----------------------------#

  replicate(N_landscapes, {

    if (arrangement == "random") {

      landscape <- matrix(0L, nrow=L, ncol=L)
      cells <- sample(plant_ids, size=L * L, replace=TRUE, prob=proportions)
      landscape[] <- cells

    } else if (arrangement == "diversified_border") {

      landscape <- make_diversified_border_crop_blocks()

    } else if (arrangement == "diversified_border_random") {

      landscape <- make_diversified_border_random()

    } else if (arrangement == "blocks_diversified_streets") {

      landscape <- make_blocks_diversified_streets()

    } else if (arrangement == "intercrop_diversified_border") {

      landscape <- make_intercrop_diversified_border()

    } else if (arrangement == "intercrop_diversified_streets") {

      landscape <- make_intercrop_diversified_streets()

    } else if (arrangement == "intercrop_push_pull_diversified_streets") {

      landscape <- make_intercrop_push_pull_diversified_streets()

    }

    return(landscape)

  }, simplify=FALSE)
}