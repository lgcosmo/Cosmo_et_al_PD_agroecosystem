#----------------------------------------------------------#
#-gen_H_matrix.R - Herbivore-compound matrix---------------#
#----------------------------------------------------------#
#
# Generates a signed matrix H encoding herbivore responses to
# compounds. Uses the compound class structure from
# define_compound_classes.R.
#
# Response rules:
#   Specialist herbivores (type matches a crop label):
#     - Focal crop compound: +1 with probability p_attract
#     - Other crop compounds: -1 with probability p_repel
#     - Generalist compounds: weak random response (p_gen_respond)
#
#   Generalist herbivores:
#     - All compounds: weak random response (p_gen_respond)


#-----------------------------#
#-Weak unstructured response--#
#-----------------------------#

# Sample a random +1 or -1 with probability p_respond, else 0.

weak_response <- function(p_respond) {
  if (runif(1L) < p_respond) sample(c(-1L, 1L), 1L) else 0L
}


#-----------------------------#
#-Herbivore row labels--------#
#-----------------------------#

# Generate unique labels for each herbivore by type and counter
# (e.g., "Specialist_crop_1_1", "Generalist_1").

make_herbivore_labels <- function(herbivore_types) {
  counters <- list()
  labels   <- character(length(herbivore_types))
  for (i in seq_along(herbivore_types)) {
    key             <- if (herbivore_types[i] == "generalist") "Generalist"
                       else paste0("Specialist_", herbivore_types[i])
    counters[[key]] <- (counters[[key]] %||% 0L) + 1L
    labels[i]       <- paste0(key, "_", counters[[key]])
  }
  labels
}


#-----------------------------#
#-Generate the H matrix------#
#-----------------------------#

# Build the herbivore x compound signed matrix. Entries are in
# {-1, 0, +1}. Specialist identity is defined by which crop-associated
# compound they track.
#
# Arguments:
#   herbivore_types  - character vector; crop labels for specialists,
#                      "generalist" for generalists
#   compound_classes - output of define_compound_classes()
#   p_attract        - prob of +1 response by specialist to focal compound
#   p_repel          - prob of -1 response by specialist to non-focal compounds
#   p_gen_respond    - prob of any nonzero response to generalist compounds
#
# Returns an integer matrix of dimensions n_herbivores x n_total.

generate_H_matrix <- function(herbivore_types, compound_classes,
                               p_attract, p_repel,
                               p_gen_respond=0.4) {

  cc           <- compound_classes
  n_herbivores <- length(herbivore_types)
  H            <- matrix(0L, nrow=n_herbivores, ncol=cc$n_total)
  colnames(H)  <- make_compound_labels(cc)
  rownames(H)  <- make_herbivore_labels(herbivore_types)

  for (i in seq_len(n_herbivores)) {
    htype <- herbivore_types[i]

    # Crop-associated compound responses
    for (crop_label in names(cc$crop_specific_idx)) {
      cidx <- cc$crop_specific_idx[crop_label]

      if (htype == "generalist") {
        H[i, cidx] <- weak_response(p_gen_respond)

      } else if (crop_label == htype) {
        # Focal compound: attracted with p_attract
        H[i, cidx] <- sample(c(1L, 0L), 1L,
                             prob=c(p_attract, 1 - p_attract))
      } else {
        # Non-focal crop compound: repelled with p_repel
        H[i, cidx] <- sample(c(-1L, 0L), 1L,
                             prob=c(p_repel, 1 - p_repel))
      }
    }

    # Generalist compound responses (all herbivore types)
    for (cidx in cc$generalist_idx)
      H[i, cidx] <- weak_response(p_gen_respond)
  }

  H
}
