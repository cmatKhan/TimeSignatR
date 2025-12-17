#' Train TimeSignature Model
#'
#' Train a TimeSignature model to predict time-of-day from gene expression data
#' using elastic net regression on circular time coordinates.
#'
#' @param expression Matrix of expression data (genes × samples). Rows are genes/features,
#'   columns are samples.
#' @param subject_ids Character or factor vector of subject IDs, one per sample.
#' @param times Numeric or character vector of sample collection times.
#'   See \code{\link{time_to_decimal}} for supported formats.
#' @param train_fraction Numeric between 0 and 1, fraction of subjects to use for training.
#'   Default: 0.5 (50% train, 50% test split).
#' @param alpha Numeric between 0 and 1, elastic net mixing parameter.
#'   alpha=1 is lasso (L1), alpha=0 is ridge (L2). Default: 0.5 (equal mix).
#' @param lambda Numeric, regularization parameter. If NULL (default), uses cv.glmnet's
#'   lambda.min (value that minimizes cross-validation error).
#' @param recalibrate Logical, whether to apply per-subject centering before training.
#'   Default: FALSE.
#' @param ... Additional arguments passed to glmnet::cv.glmnet()
#'
#' @return A TimeSignature object containing:
#'   - Trained cross-validated elastic net model
#'   - Selected features and coefficients
#'   - Training configuration
#'
#' @details
#' **Algorithm:**
#' 1. Optionally recalibrate expression data by centering each subject's samples
#' 2. Convert times to circular (X, Y) coordinates: X=sin(angle), Y=cos(angle)
#' 3. Train/test split at the SUBJECT level (not sample level)
#' 4. Fit multi-response elastic net: predict both X and Y simultaneously
#' 5. Use cross-validation to select optimal lambda
#' 6. Extract non-zero coefficients
#'
#' **Why circular encoding?**
#' Time is cyclical: 23:00 and 01:00 are close, not 22 hours apart.
#' By encoding time as (sin, cos) coordinates on a unit circle, elastic net
#' can learn this circular structure naturally.
#'
#' **Train/test split:**
#' Splitting by subject (not by sample) prevents data leakage: all samples
#' from a subject go into either training or test set, never both.
#'
#' @family model-training
#' @export
#'
#' @examples
#' \dontrun{
#' # Create example data
#' n_genes <- 100
#' n_samples <- 40
#' expr <- matrix(rnorm(n_genes * n_samples), nrow = n_genes)
#' subject_ids <- rep(paste0("subj", 1:10), each = 4)
#' times <- rep(c(0, 6, 12, 18), 10) + rnorm(n_samples, sd = 0.5)
#'
#' # Train model
#' model <- train_timesignature(
#'   expression = expr,
#'   subject_ids = subject_ids,
#'   times = times,
#'   train_fraction = 0.5,
#'   alpha = 0.5
#' )
#'
#' # View model
#' show(model)
#' }
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
train_timesignature <- function(expression,
                                subject_ids,
                                times,
                                train_fraction = 0.5,
                                alpha = 0.5,
                                lambda = NULL,
                                recalibrate = FALSE,
                                ...) {
  # Check for glmnet
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Package 'glmnet' is required for training. Please install it with install.packages('glmnet')")
  }

  # Validate inputs
  .validate_training_inputs(expression, subject_ids, times)

  # Validate parameters
  if (train_fraction <= 0 || train_fraction >= 1) {
    stop("train_fraction must be between 0 and 1")
  }
  if (alpha < 0 || alpha > 1) {
    stop("alpha must be between 0 and 1")
  }

  # Subject-level train/test split
  unique_subjects <- unique(subject_ids)
  n_train_subjects <- round(train_fraction * length(unique_subjects))
  train_subjects <- sample(unique_subjects, size = n_train_subjects, replace = FALSE)
  is_train <- subject_ids %in% train_subjects

  # Optional recalibration
  if (recalibrate) {
    x_data <- t(recalibrate_expression(expression, subject_ids))
  } else {
    x_data <- t(expression)
  }

  # Convert times to XY coordinates (circular encoding)
  y_data <- time_to_xy(times)

  # Fit cross-validated elastic net
  # family="mgaussian" for multi-response (predicting both X and Y)
  cv_fit <- glmnet::cv.glmnet(
    x = x_data[is_train, ],
    y = y_data[is_train, ],
    keep = TRUE,
    alpha = alpha,
    family = "mgaussian",
    ...
  )

  # Determine lambda
  if (is.null(lambda)) {
    lambda <- cv_fit$lambda.min
  }

  # Extract coefficients (filter to non-zero)
  coef_list <- coef(cv_fit, s = lambda)
  coef_matrix <- as.matrix(do.call(cbind, coef_list))

  # Remove intercept row and features that are zero for both X and Y
  coef_no_intercept <- coef_matrix[-1, , drop = FALSE]
  has_nonzero <- rowSums(coef_no_intercept != 0) > 0
  coef_selected <- coef_no_intercept[has_nonzero, , drop = FALSE]

  # Create TimeSignature object
  model <- methods::new("TimeSignature",
    cv_fit = cv_fit,
    coefficients = coef_selected,
    lambda = lambda,
    alpha = alpha,
    recalibrated = recalibrate,
    train_subjects = as.character(train_subjects),
    metadata = list(
      n_features = nrow(expression),
      n_samples = ncol(expression),
      n_train_samples = sum(is_train),
      n_selected_features = nrow(coef_selected),
      train_fraction = train_fraction
    )
  )

  return(model)
}

#' Show method for TimeSignature objects
#'
#' @param object A TimeSignature object
#'
#' @export
#' @rdname TimeSignature-methods
setMethod("show", "TimeSignature", function(object) {
  cat("TimeSignature Model\n")
  cat("===================\n\n")

  cat(sprintf("Selected features: %d\n", nrow(object@coefficients)))
  cat(sprintf("Regularization (lambda): %.4f\n", object@lambda))
  cat(sprintf("Elastic net mixing (alpha): %.2f\n", object@alpha))
  cat(sprintf("Per-subject recalibration: %s\n", ifelse(object@recalibrated, "Yes", "No")))

  if (length(object@metadata) > 0) {
    cat(sprintf("\nTraining set: %d subjects, %d samples\n",
      length(object@train_subjects),
      object@metadata$n_train_samples
    ))
    cat(sprintf("Total features: %d\n", object@metadata$n_features))
  }

  cat("\nUse predict() to make predictions on new data\n")
  cat("Use coef() to extract feature coefficients\n")
})

#' Extract coefficients from TimeSignature model
#'
#' @param object A TimeSignature object
#' @param ... Additional arguments (ignored)
#'
#' @return Matrix of coefficients (features × 2), with columns for timeX and timeY
#'
#' @export
#' @rdname TimeSignature-methods
setMethod("coef", "TimeSignature", function(object, ...) {
  return(object@coefficients)
})
