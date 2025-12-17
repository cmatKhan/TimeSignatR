#' Data Preprocessing Functions
#'
#' Functions for normalizing and recalibrating expression data before
#' TimeSignature training.
#'
#' @name preprocessing
NULL

#' Recalibrate expression data by subject
#'
#' Centers expression data on a per-subject basis by subtracting each
#' subject's mean expression. This removes between-subject baseline
#' differences and focuses the model on within-subject temporal patterns.
#'
#' @param expression_matrix Matrix of expression data (genes × samples).
#'   Rows are genes/features, columns are samples.
#' @param subject_ids Character or factor vector of subject IDs, one per sample.
#'   Must have length equal to ncol(expression_matrix).
#'
#' @return Matrix of the same dimensions as expression_matrix, with each
#'   subject's samples centered to have mean zero.
#'
#' @details
#' For each subject:
#' 1. Subset samples belonging to that subject
#' 2. Calculate mean expression across those samples for each gene
#' 3. Subtract the subject-specific mean from each gene's expression
#'
#' This transformation:
#' - Removes inter-individual baseline differences
#' - Preserves within-subject temporal dynamics
#' - Results in fold-change-like values relative to each subject's average
#'
#' The original column order is preserved in the output.
#'
#' @family preprocessing
#' @export
#'
#' @examples
#' # Create example data: 10 genes, 20 samples from 4 subjects
#' expr <- matrix(rnorm(200, mean = 100, sd = 20), nrow = 10, ncol = 20)
#' colnames(expr) <- paste0("sample", 1:20)
#' rownames(expr) <- paste0("gene", 1:10)
#'
#' # Subject IDs: 5 samples per subject
#' subject_ids <- rep(paste0("subj", 1:4), each = 5)
#'
#' # Recalibrate
#' expr_recal <- recalibrate_expression(expr, subject_ids)
#'
#' # Check: each subject's samples now have mean ~0 for each gene
#' colMeans(expr_recal[, subject_ids == "subj1"])
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
recalibrate_expression <- function(expression_matrix, subject_ids) {
  # Validate inputs
  if (ncol(expression_matrix) != length(subject_ids)) {
    stop("Number of samples in expression_matrix must match length of subject_ids")
  }

  # expression_matrix is genes × samples
  # Transpose to samples × genes for easier subject-wise operations
  exprs_t <- as.data.frame(t(expression_matrix))

  # Split by subject
  exprs_by_subject <- split(exprs_t, subject_ids)

  # Center each subject's data (scale with center=TRUE, scale=FALSE)
  centered_by_subject <- lapply(exprs_by_subject, scale, center = TRUE, scale = FALSE)

  # Recombine
  centered_combined <- t(do.call(rbind, centered_by_subject))

  # Restore original column order
  centered_ordered <- centered_combined[, colnames(expression_matrix)]

  return(centered_ordered)
}

#' Validate expression data and metadata inputs
#'
#' Internal function to check that expression data, subject IDs, and times
#' are compatible and properly formatted.
#'
#' @param expression Matrix of expression values
#' @param subject_ids Vector of subject identifiers
#' @param times Vector of time values
#'
#' @return TRUE if validation passes, otherwise throws an error
#'
#' @importFrom stats var
#' @keywords internal
.validate_training_inputs <- function(expression, subject_ids, times) {
  # Dimension checks
  n_samples <- ncol(expression)

  if (length(subject_ids) != n_samples) {
    stop(sprintf(
      "Length of subject_ids (%d) must match number of samples (%d)",
      length(subject_ids), n_samples
    ))
  }

  if (length(times) != n_samples) {
    stop(sprintf(
      "Length of times (%d) must match number of samples (%d)",
      length(times), n_samples
    ))
  }

  # Time validation
  decimal_times <- time_to_decimal(times)
  if (any(is.na(decimal_times))) {
    stop("Some time values could not be converted to decimal format")
  }

  if (any(decimal_times < 0 | decimal_times >= 24)) {
    stop("Time values must be in [0, 24) range after conversion to decimal format")
  }

  # Missing values check
  if (anyNA(expression)) {
    warning("Expression matrix contains NA values. These may cause issues during training.")
  }

  # Check for constant features
  feature_vars <- apply(expression, 1, stats::var, na.rm = TRUE)
  if (any(feature_vars == 0, na.rm = TRUE)) {
    n_constant <- sum(feature_vars == 0, na.rm = TRUE)
    warning(sprintf(
      "%d feature(s) have zero variance and will not contribute to the model",
      n_constant
    ))
  }

  return(TRUE)
}
