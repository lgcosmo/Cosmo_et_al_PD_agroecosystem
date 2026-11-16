#----------------------------------------------------------#
#-postprocess_spatial_simulations.R------------------------#
#----------------------------------------------------------#
#
# Stream-process the raw spatial simulation files produced by
# main_simulations_theoretical.R. Each raw file stores the stationary
# distribution of the Markov-chain movement model, interpreted in the
# Methods as herbivore pressure. This script converts those cell- and
# plant-level pressure values into summaries used by the figures and
# analytical comparisons.
#
# Each raw file is read, summarised, and released before the next file
# is loaded, so the script never rebuilds the full simulation object
# in memory.
#
# Input  : outputs/spatial_simulations/raw/*.rds
# Output : outputs/spatial_simulations/theoretical_simulations_summary.rds
#          outputs/spatial_simulations/visit_summary.rds

library(here)
library(dplyr)
library(purrr)

source(here("src", "project_settings.R"))
source(here("src", "neutral_movement_baseline.R"))


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

output_dir <- here("outputs", "spatial_simulations")
raw_dir    <- file.path(output_dir, "raw")

dir.create(output_dir, showWarnings=FALSE, recursive=TRUE)

L <- landscape_size

neutral_cells <- compute_neutral_cell_visitation(L)

raw_files <- list.files(
  raw_dir,
  pattern="^sim_.*\\.rds$",
  full.names=TRUE
)

if (length(raw_files) == 0L)
  stop("No raw simulation files found in outputs/spatial_simulations/raw.")

cat("Post-processing ", length(raw_files), " raw simulation files.\n", sep="")


#-----------------------------#
#-Per-file summaries----------#
#-----------------------------#

normalise_visitation <- function(results_df) {

  # Normalise within each landscape x network x herbivore run so each
  # stationary distribution sums to one before category or plant
  # herbivore-pressure summaries are computed.
  results_df <- results_df |>
    group_by(landscape_id, network_id, herbivore_species,
             k, n_cross, herbivore_scenario, arrangement) |>
    mutate(
      visit_freq = long_term_visit_frequency /
        sum(long_term_visit_frequency, na.rm=TRUE)
    ) |>
    ungroup()

  return(results_df)
}

# Species-level herbivore-pressure summary for analyses
# that need plant identities rather than crop/non-crop categories.
# These means describe realized herbivore pressure on each plant species
# after plant chemistry and spatial arrangement have both acted.
summarise_per_plant <- function(results_df) {

  results_summary <- results_df |>
    group_by(k, n_cross, herbivore_scenario, arrangement,
             plant_id, plant_category, herbivore_species) |>
    summarise(
      visit_freq_mean = mean(visit_freq, na.rm=TRUE),
      visit_freq_sd   = sd(visit_freq, na.rm=TRUE),
      n_replicates    = n(),
      .groups="drop"
    )

  return(results_summary)
}

# Category-level herbivore pressure relative to the neutral movement
# baseline for the same grid and arrangement. The neutral baseline
# accounts for geometric exposure of each cell under local movement
# without chemistry, so relative values isolate the chemical
# contribution to crop and non-crop herbivore pressure.
summarise_visit_categories <- function(results_df) {

  # One row per landscape x network x herbivore run
  visit_runs <- results_df |>
    left_join(
      neutral_cells |> select(site_id, neutral_cell_visit),
      by="site_id"
    ) |>
    group_by(k, n_cross, herbivore_scenario, arrangement,
             landscape_id, network_id, herbivore_species) |>
    summarise(
      ltvf_crop = sum(
        long_term_visit_frequency[plant_category == "crop"],
        na.rm=TRUE
      ),
      ltvf_noncrop = sum(
        long_term_visit_frequency[plant_category != "crop"],
        na.rm=TRUE
      ),
      ltvf_total = sum(long_term_visit_frequency, na.rm=TRUE),
      neutral_crop = sum(
        neutral_cell_visit[plant_category == "crop"],
        na.rm=TRUE
      ),
      neutral_noncrop = sum(
        neutral_cell_visit[plant_category != "crop"],
        na.rm=TRUE
      ),
      .groups="drop"
    ) |>
    mutate(
      visit_freq_crop = ltvf_crop / ltvf_total,
      visit_freq_noncrop = ltvf_noncrop / ltvf_total,
      relative_visit_crop = visit_freq_crop / neutral_crop,
      relative_visit_noncrop = visit_freq_noncrop / neutral_noncrop
    )

  visit_summary <- visit_runs |>
    group_by(k, n_cross, herbivore_scenario, arrangement) |>
    summarise(
      visit_freq_crop_mean = mean(visit_freq_crop, na.rm=TRUE),
      visit_freq_crop_sd = sd(visit_freq_crop, na.rm=TRUE),
      visit_freq_noncrop_mean = mean(visit_freq_noncrop, na.rm=TRUE),
      visit_freq_noncrop_sd = sd(visit_freq_noncrop, na.rm=TRUE),
      neutral_crop_mean = mean(neutral_crop, na.rm=TRUE),
      neutral_noncrop_mean = mean(neutral_noncrop, na.rm=TRUE),
      relative_visit_crop_mean = mean(relative_visit_crop, na.rm=TRUE),
      relative_visit_crop_sd = sd(relative_visit_crop, na.rm=TRUE),
      relative_visit_noncrop_mean = mean(relative_visit_noncrop, na.rm=TRUE),
      relative_visit_noncrop_sd = sd(relative_visit_noncrop, na.rm=TRUE),
      n_replicates = n(),
      .groups="drop"
    )

  # Standard errors use the network replicate as the unit of
  # replication. Herbivores belong to a network and the same landscape
  # replicates are used with every network, so each network is first
  # averaged across its herbivores and landscapes. The standard error is
  # then computed across networks.
  network_summary <- visit_runs |>
    group_by(k, n_cross, herbivore_scenario, arrangement, network_id) |>
    summarise(
      relative_visit_crop = mean(relative_visit_crop, na.rm=TRUE),
      relative_visit_noncrop = mean(relative_visit_noncrop, na.rm=TRUE),
      .groups="drop"
    ) |>
    group_by(k, n_cross, herbivore_scenario, arrangement) |>
    summarise(
      relative_visit_crop_se =
        sd(relative_visit_crop, na.rm=TRUE) / sqrt(n()),
      relative_visit_noncrop_se =
        sd(relative_visit_noncrop, na.rm=TRUE) / sqrt(n()),
      n_networks = n(),
      .groups="drop"
    )

  visit_summary <- visit_summary |>
    left_join(
      network_summary,
      by=c("k", "n_cross", "herbivore_scenario", "arrangement")
    )

  return(visit_summary)
}

process_file <- function(path) {

  cat("Processing ", basename(path), "\n", sep="")

  raw_results <- readRDS(path)

  cell_results_df  <- raw_results$cell_results
  plant_results_df <- raw_results$plant_results

  cell_results_df  <- normalise_visitation(cell_results_df)
  plant_results_df <- normalise_visitation(plant_results_df)

  # Keep per-plant and category summaries separate. They answer
  # different ecological questions and are consumed by different figure
  # scripts.
  processed <- list(
    results_summary = summarise_per_plant(plant_results_df),
    visit_summary   = summarise_visit_categories(cell_results_df)
  )

  rm(raw_results, cell_results_df, plant_results_df)
  gc(verbose=FALSE)

  return(processed)
}


#-----------------------------#
#-Streaming post-processing---#
#-----------------------------#

processed_files <- lapply(raw_files, process_file)

results_summary <- map_dfr(processed_files, "results_summary")
visit_summary   <- map_dfr(processed_files, "visit_summary")

saveRDS(
  results_summary,
  file.path(output_dir, "theoretical_simulations_summary.rds")
)

saveRDS(
  visit_summary,
  file.path(output_dir, "visit_summary.rds")
)

cat("Done.\n")
cat("  outputs/spatial_simulations/theoretical_simulations_summary.rds\n")
cat("  outputs/spatial_simulations/visit_summary.rds\n")
