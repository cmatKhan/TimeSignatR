#' TimeSignature S4 Class
#'
#' An S4 class to represent a trained TimeSignature model for predicting
#' time-of-day from gene expression data.
#'
#' @slot cv_fit A cv.glmnet object containing the cross-validated elastic net model
#' @slot coefficients A matrix of selected features and their X/Y coefficients
#' @slot lambda Numeric, the regularization parameter used for predictions
#' @slot alpha Numeric, the elastic net mixing parameter (0=ridge, 1=lasso)
#' @slot recalibrated Logical, whether per-subject centering was applied during training
#' @slot train_subjects Character vector of subject IDs used in the training set
#' @slot metadata List containing additional training configuration and metadata
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
#'
#' @export
setClass("TimeSignature",
  slots = c(
    cv_fit = "ANY",              # cv.glmnet object (using ANY to avoid strict dependency)
    coefficients = "matrix",     # Selected features × (X, Y) coefficients
    lambda = "numeric",          # Regularization parameter used
    alpha = "numeric",           # Elastic net mixing (0=ridge, 1=lasso)
    recalibrated = "logical",    # Per-subject centering applied?
    train_subjects = "character", # Subject IDs in training set
    metadata = "list"            # Training configuration
  ),
  prototype = list(
    cv_fit = NULL,
    coefficients = matrix(0, 0, 0),
    lambda = numeric(0),
    alpha = 0.5,
    recalibrated = FALSE,
    train_subjects = character(0),
    metadata = list()
  )
)

#' Validity check for TimeSignature objects
#'
#' @keywords internal
setValidity("TimeSignature", function(object) {
  errors <- character()

  # Check alpha is between 0 and 1
  if (length(object@alpha) > 0 && (object@alpha < 0 || object@alpha > 1)) {
    errors <- c(errors, "alpha must be between 0 and 1")
  }

  # Check lambda is positive
  if (length(object@lambda) > 0 && object@lambda < 0) {
    errors <- c(errors, "lambda must be non-negative")
  }

  # Check coefficients has 2 columns (X and Y)
  if (nrow(object@coefficients) > 0 && ncol(object@coefficients) != 2) {
    errors <- c(errors, "coefficients matrix must have 2 columns (timeX, timeY)")
  }

  if (length(errors) == 0) TRUE else errors
})
