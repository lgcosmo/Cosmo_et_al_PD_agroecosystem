#----------------------------------------------------------#
#-project_labels.R-----------------------------------------#
#----------------------------------------------------------#
#
# Reusable semantic labels and palettes shared across plotting and
# validation scripts. Figure-specific line breaks and shortened labels
# remain local to the calling script.
#
# Input  : none
# Output : named label vectors and colour palettes


#-----------------------------#
#-Plant labels----------------#
#-----------------------------#

plant_labels <- c(
  crop_1        = "Crop 1",
  crop_2        = "Crop 2",
  crop_3        = "Crop 3",
  companion_1   = "Companion",
  spontaneous_1 = "Spontaneous 1",
  spontaneous_2 = "Spontaneous 2"
)

plant_category_labels <- c(
  crop       = "Crop",
  `non-crop` = "Non-crop"
)


#-----------------------------#
#-Arrangement labels----------#
#-----------------------------#

arrangement_names <- c(
  diversified_border_random =
    "Diversified border (random)",
  diversified_border =
    "Diversified border (crop blocks)",
  blocks_diversified_streets =
    "Crop blocks with diversified alleys",
  intercrop_diversified_border =
    "Intercrop with diversified border",
  intercrop_diversified_streets =
    "Intercrop with diversified alleys",
  intercrop_push_pull_diversified_streets =
    "Intercrop border + diversified alleys",
  random =
    "Random"
)


#-----------------------------#
#-Colour palettes-------------#
#-----------------------------#

plant_category_palette <- c(
  Crop       = "#D95F02",
  `Non-crop` = "#1B9E77"
)

plant_species_palette <- c(
  `Crop 1`        = "#8C2D04",
  `Crop 2`        = "#D95F0E",
  `Crop 3`        = "#FDAE6B",
  Companion       = "#005A32",
  `Spontaneous 1` = "#238B45",
  `Spontaneous 2` = "#A1D99B"
)

plant_role_palette <- c(
  crop        = "#D95F02",
  companion   = "#1B9E77",
  spontaneous = "#66A61E"
)
