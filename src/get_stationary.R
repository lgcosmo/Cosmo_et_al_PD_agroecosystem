#----------------------------------------------------------#
#-get_stationary.R - Stationary distribution solver--------#
#----------------------------------------------------------#
#
# Finds the stationary distribution of a Markov chain transition
# matrix. Tries the efficient RSpectra::eigs solver first and
# falls back to base::eigen if it fails.
#
# Sparse transition matrices are stored as Matrix objects, so their
# transpose must be taken with Matrix::t() when Matrix is not attached
# by the calling script.


#-----------------------------#
#-Stationary distribution-----#
#-----------------------------#

# Find the left eigenvector for eigenvalue 1 of the transition matrix.
# The stationary distribution gives the long-term herbivore pressure
# on each cell in the landscape.
#
# Arguments:
#   T_matrix - transition matrix (sparse or dense)
#
# Returns a numeric vector summing to 1.

get_stationary <- function(T_matrix) {

  # Matrix::sparseMatrix() returns an S4 Matrix object whose transpose
  # method is not available through base::t() unless Matrix is attached.
  T_transpose <- if (inherits(T_matrix, "Matrix")) {
    Matrix::t(T_matrix)
  } else {
    t(T_matrix)
  }

  # Try efficient sparse solver first
  eig_result <- tryCatch({
    RSpectra::eigs(A=T_transpose, k=1, which="LM",
                   opts=list(ncv=8, maxiter=10000))
  }, error=function(e) NULL,
     warning=function(w) NULL)

  stationary <- NULL

  if (!is.null(eig_result)) {
    vec <- as.numeric(Re(eig_result$vectors))
    vec <- vec / sum(vec)
    if (sum(vec) != 0 && all(is.finite(vec)))
      stationary <- vec
  }

  # Fall back to base::eigen if the sparse solver failed
  if (is.null(stationary)) {
    message("Falling back to base::eigen for stationary distribution.")
    eig_result <- eigen(as.matrix(T_transpose))
    idx        <- which.min(abs(eig_result$values - 1))
    vec        <- Re(eig_result$vectors[, idx])
    stationary <- vec / sum(vec)
  }

  stationary
}
