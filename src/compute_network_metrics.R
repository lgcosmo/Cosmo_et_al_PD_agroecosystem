#----------------------------------------------------------#
#-compute_network_metrics.R--------------------------------#
#----------------------------------------------------------#
#
# Network mechanism metrics. The signed suitability matrix S is
# transformed into the herbivore preference network
#
#   P_hp = exp(S_hp) / sum_q exp(S_hq),
#
# so every herbivore distributes a total preference probability of 1
# across plant species before spatial arrangement acts on the system.
#
# Input  : a signed herbivore x plant suitability matrix S
# Output : herbivore preference network P, total crop preference, and
#          plant indirect effects in R = P'P / (n_H / n_P^2)


#-----------------------------#
#-Preference network----------#
#-----------------------------#

# Convert the signed suitability matrix S into the herbivore
# preference network P. Each row of P sums to one.
#
# Arguments:
#   S - signed herbivore x plant suitability matrix
#
# Returns a positive herbivore x plant matrix with unit row sums.
compute_herbivore_preference_network <- function(S) {

  W <- exp(S)

  P <- sweep(
    W,
    MARGIN=1,
    STATS=rowSums(W),
    FUN="/"
  )

  return(P)
}

# Alias retained for scripts that still request P through the earlier
# helper name.
compute_choice_probability_network <- function(S) {
  compute_herbivore_preference_network(S)
}


#-----------------------------#
#-Plant indirect effects------#
#-----------------------------#

# Project herbivore preferences onto plants and express the resulting
# plant x plant matrix relative to the expectation under uniform plant
# preference. Values above one indicate that two plants share herbivore
# preferences more strongly than expected under uniform preference.
# Values below one indicate weaker shared preference.
#
# Arguments:
#   P - herbivore x plant preference-probability matrix
#
# Returns a plant x plant matrix where 1 is the neutral expectation.
compute_plant_indirect_effects_matrix <- function(P) {

  plant_preference_projection <- t(P) %*% P
  uniform_indirect_effect <- nrow(P) / ncol(P)^2

  R <- plant_preference_projection / uniform_indirect_effect

  return(R)
}

# Alias retained for scripts that still request R through this helper
# name.
compute_choice_reinforcement_matrix <- function(P) {
  compute_plant_indirect_effects_matrix(P)
}

# Alias retained for scripts that still request R through this helper
# name.
compute_relative_plant_projection <- function(P) {
  compute_plant_indirect_effects_matrix(P)
}


#-----------------------------#
#-Crop-level summaries--------#
#-----------------------------#

# Mean preference probability assigned to crops by herbivores before
# any spatial arrangement is imposed.
#
# Arguments:
#   P           - herbivore x plant preference-probability matrix
#   plant_roles - character vector of plant roles
#
# Returns a scalar probability in [0, 1].
compute_total_crop_preference <- function(P, plant_roles) {

  crop_ids <- which(plant_roles == "crop")

  total_crop_preference <- mean(
    rowSums(P[, crop_ids, drop=FALSE])
  )

  return(total_crop_preference)
}

# Alias retained for scripts that still use the previous helper name.
compute_total_crop_choice_probability <- function(P, plant_roles) {
  compute_total_crop_preference(P, plant_roles)
}

# Mean between-species crop-crop plant indirect effect in R, expressed
# relative to uniform herbivore preference. This is a network-only
# quantity: it measures shared crop preference before spatial
# arrangement filters those indirect effects. Self-pairs are excluded
# so the summary matches the crop-crop links drawn in Figure 2.
#
# Arguments:
#   P           - herbivore x plant preference-probability matrix
#   plant_roles - character vector of plant roles
#
# Returns a scalar where 1 is the neutral expectation.
compute_mean_crop_crop_indirect_effect <- function(P, plant_roles) {

  crop_ids <- which(plant_roles == "crop")
  R <- compute_plant_indirect_effects_matrix(P)

  if (length(crop_ids) < 2L)
    return(NA_real_)

  crop_block <- R[crop_ids, crop_ids, drop=FALSE]

  mean_crop_crop_indirect_effect <- mean(
    crop_block[upper.tri(crop_block)],
    na.rm=TRUE
  )

  return(mean_crop_crop_indirect_effect)
}

# Alias retained for scripts that still use the previous helper name.
compute_crop_crop_reinforcement <- function(P, plant_roles) {
  compute_mean_crop_crop_indirect_effect(P, plant_roles)
}

# Mean crop self-effect in R, expressed relative to uniform herbivore
# preference. This quantity is the diagonal counterpart of the
# crop-crop summary and measures how strongly each crop shares
# herbivore preference with itself.
#
# Arguments:
#   P           - herbivore x plant preference-probability matrix
#   plant_roles - character vector of plant roles
#
# Returns a scalar where 1 is the neutral expectation.
compute_mean_crop_self_indirect_effect <- function(P, plant_roles) {

  crop_ids <- which(plant_roles == "crop")

  if (length(crop_ids) == 0L)
    return(NA_real_)

  R <- compute_plant_indirect_effects_matrix(P)

  mean_crop_self_indirect_effect <- mean(
    diag(R)[crop_ids],
    na.rm=TRUE
  )

  return(mean_crop_self_indirect_effect)
}

# Mean crop/non-crop plant indirect effect in R, expressed relative to
# uniform herbivore preference. Because R is symmetric, this measures
# how strongly crops and non-crops share herbivore preference before
# any spatial arrangement is imposed.
#
# Arguments:
#   P           - herbivore x plant preference-probability matrix
#   plant_roles - character vector of plant roles
#
# Returns a scalar where 1 is the neutral expectation.
compute_mean_noncrop_crop_indirect_effect <- function(P, plant_roles) {

  crop_ids    <- which(plant_roles == "crop")
  noncrop_ids <- which(plant_roles != "crop")

  if (length(crop_ids) == 0L || length(noncrop_ids) == 0L)
    return(NA_real_)

  R <- compute_plant_indirect_effects_matrix(P)

  mean_noncrop_crop_indirect_effect <- mean(
    R[noncrop_ids, crop_ids, drop=FALSE],
    na.rm=TRUE
  )

  return(mean_noncrop_crop_indirect_effect)
}

# Summarise the network-only quantities shown in Figure 2. These
# metrics are computed before spatial arrangement acts on the system.
#
# Arguments:
#   P           - herbivore x plant preference-probability matrix
#   plant_roles - character vector of plant roles
#
# Returns a one-row data frame with crop preference, crop-crop
# indirect effects, crop self-effects, and crop/non-crop indirect
# effects.
summarise_preference_network_metrics <- function(P, plant_roles) {

  preference_metrics <- data.frame(
    total_crop_choice_probability =
      compute_total_crop_preference(P, plant_roles),
    crop_crop_reinforcement =
      compute_mean_crop_crop_indirect_effect(P, plant_roles),
    crop_self_reinforcement =
      compute_mean_crop_self_indirect_effect(P, plant_roles),
    noncrop_crop_reinforcement =
      compute_mean_noncrop_crop_indirect_effect(P, plant_roles),
    stringsAsFactors=FALSE
  )

  return(preference_metrics)
}


#-----------------------------#
#-Representative networks-----#
#-----------------------------#

# Average a list of equal-sized matrices without changing their
# dimensions or names.
mean_network_matrix <- function(matrices) {

  mean_matrix <- Reduce("+", matrices) / length(matrices)

  return(mean_matrix)
}

# Compute a simple mean squared distance between two matrices. This is
# used only to select representative drawings; it does not enter the
# reported network summaries.
matrix_mean_squared_distance <- function(A, B) {
  mean((A - B)^2)
}

# Scale distances within one scenario, guarding against identical
# replicate matrices where the median distance can be zero.
scale_network_distance <- function(x) {

  denominator <- median(x, na.rm=TRUE)

  if (!is.finite(denominator) || denominator <= 0)
    denominator <- 1

  return(x / denominator)
}

# Compute matrix-level distances used to choose representative network
# drawings. The representative network should be close to the scenario
# mean in P and R while also preserving the direction of crop-crop
# indirect effects.
#
# Arguments:
#   choice_network_objects - list with scenario_id, network_id, P, and
#                            R_choice for each replicate
#   plant_roles_by_scenario - named list mapping scenario_id to plant
#                             role vectors
#
# Returns a data frame with one row per network replicate.
compute_representative_network_distances <- function(choice_network_objects,
                                                     plant_roles_by_scenario) {

  scenario_ids <- unique(vapply(choice_network_objects, `[[`,
                                character(1), "scenario_id"))

  scenario_mean_matrices <- lapply(scenario_ids, function(id) {

    idx <- vapply(choice_network_objects, function(x) {
      identical(x$scenario_id, id)
    }, logical(1))

    P_matrices <- lapply(choice_network_objects[idx], `[[`, "P")
    R_matrices <- lapply(choice_network_objects[idx], `[[`, "R_choice")

    return(list(
      P_mean = mean_network_matrix(P_matrices),
      R_choice_mean = mean_network_matrix(R_matrices)
    ))
  })

  names(scenario_mean_matrices) <- scenario_ids

  representative_distances <- lapply(choice_network_objects, function(x) {

    scenario_mean <- scenario_mean_matrices[[x$scenario_id]]
    plant_roles   <- plant_roles_by_scenario[[x$scenario_id]]
    crop_ids      <- which(plant_roles == "crop")
    neutral_choice <- 1 / ncol(x$P)

    crop_block <- x$R_choice[crop_ids, crop_ids, drop=FALSE]
    crop_pair_values <- crop_block[upper.tri(crop_block)]

    data.frame(
      scenario_id = x$scenario_id,
      network_id = x$network_id,
      P_distance =
        matrix_mean_squared_distance(x$P, scenario_mean$P_mean),
      R_choice_distance =
        matrix_mean_squared_distance(x$R_choice,
                                     scenario_mean$R_choice_mean),
      crop_pair_above_neutral =
        sum(crop_pair_values > 1),
      crop_pair_below_neutral =
        sum(crop_pair_values < 1),
      crop_pair_neutral_distance =
        sum(abs(crop_pair_values - 1)),
      crop_pair_sd =
        sd(crop_pair_values),
      neutral_herbivore_rows =
        sum(apply(x$P, 1, function(v) {
          all(abs(v - neutral_choice) <= .Machine$double.eps)
        })),
      stringsAsFactors=FALSE
    )
  })

  representative_distances <- do.call(rbind, representative_distances)

  return(representative_distances)
}

# Select one representative network per chemistry scenario for Figure
# 3. The score prioritises the scalar summaries shown in panels b and
# c, then uses matrix-level distances to keep the network drawings close
# to the average P and R structure of each scenario.
#
# Arguments:
#   choice_network_replicates - data frame of replicate-level network
#                               summary metrics
#   choice_network_objects    - list with scenario_id, network_id, P,
#                               and R_choice for each replicate
#   plant_roles_by_scenario   - named list mapping scenario_id to plant
#                               role vectors
#
# Returns one selected replicate per scenario.
select_representative_networks <- function(choice_network_replicates,
                                           choice_network_objects,
                                           plant_roles_by_scenario) {

  representative_distances <- compute_representative_network_distances(
    choice_network_objects  = choice_network_objects,
    plant_roles_by_scenario = plant_roles_by_scenario
  )

  scenario_ids <- unique(choice_network_replicates$scenario_id)

  selected_replicates <- lapply(scenario_ids, function(id) {

    candidate_data <- choice_network_replicates[
      choice_network_replicates$scenario_id == id,
    ]

    candidate_data <- merge(
      candidate_data,
      representative_distances,
      by=c("scenario_id", "network_id"),
      all.x=TRUE,
      sort=FALSE
    )

    crop_choice_mean <- mean(
      candidate_data$total_crop_choice_probability,
      na.rm=TRUE
    )
    crop_choice_sd <- sd(
      candidate_data$total_crop_choice_probability,
      na.rm=TRUE
    )
    crop_reinforcement_mean <- mean(
      candidate_data$crop_crop_reinforcement,
      na.rm=TRUE
    )
    crop_reinforcement_sd <- sd(
      candidate_data$crop_crop_reinforcement,
      na.rm=TRUE
    )
    noncrop_reinforcement_mean <- mean(
      candidate_data$noncrop_crop_reinforcement,
      na.rm=TRUE
    )
    noncrop_reinforcement_sd <- sd(
      candidate_data$noncrop_crop_reinforcement,
      na.rm=TRUE
    )

    if (!is.finite(crop_choice_sd) || crop_choice_sd == 0)
      crop_choice_sd <- 1
    if (!is.finite(crop_reinforcement_sd) ||
        crop_reinforcement_sd == 0)
      crop_reinforcement_sd <- 1
    if (!is.finite(noncrop_reinforcement_sd) ||
        noncrop_reinforcement_sd == 0)
      noncrop_reinforcement_sd <- 1

    crop_choice_z <- (
      candidate_data$total_crop_choice_probability - crop_choice_mean
    ) / crop_choice_sd

    crop_reinforcement_z <- (
      candidate_data$crop_crop_reinforcement - crop_reinforcement_mean
    ) / crop_reinforcement_sd

    noncrop_reinforcement_z <- (
      candidate_data$noncrop_crop_reinforcement -
        noncrop_reinforcement_mean
    ) / noncrop_reinforcement_sd

    crop_pair_direction_penalty <- ifelse(
      crop_reinforcement_mean > 1.05,
      candidate_data$crop_pair_below_neutral,
      ifelse(
        crop_reinforcement_mean < 0.95,
        candidate_data$crop_pair_above_neutral,
        candidate_data$crop_pair_neutral_distance
      )
    )

    candidate_data$representative_score <-
      3.0 * crop_choice_z^2 +
      3.0 * crop_reinforcement_z^2 +
      1.0 * noncrop_reinforcement_z^2 +
      0.15 * scale_network_distance(candidate_data$P_distance) +
      0.20 * scale_network_distance(candidate_data$R_choice_distance) +
      0.45 * crop_pair_direction_penalty +
      0.08 * candidate_data$crop_pair_sd +
      0.10 * candidate_data$neutral_herbivore_rows

    selected_row <- which.min(candidate_data$representative_score)

    return(candidate_data[selected_row, ])
  })

  selected_replicates <- do.call(rbind, selected_replicates)
  row.names(selected_replicates) <- NULL

  return(selected_replicates)
}
