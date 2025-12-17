#' Predict Time-of-Day from Expression Data
#'
#' Make predictions using a trained TimeSignature model.
#'
#' @param object A TimeSignature object (trained model)
#' @param newdata Matrix of expression data (genes × samples) for prediction.
#'   If NULL, returns predictions on the training data.
#' @param ... Additional arguments (currently unused)
#'
#' @return Numeric vector of predicted times in decimal 24-hour format (0-24)
#'
#' @details
#' **Prediction process:**
#' 1. Apply trained elastic net model to new expression data
#' 2. Get predicted XY coordinates (sine/cosine of time angle)
#' 3. Convert XY back to decimal time using atan2
#'
#' If newdata is NULL, returns predictions for the data used during training.
#'
#' **Input requirements:**
#' - newdata must have the same number of genes (rows) as the training data
#' - Gene order should match the training data (row names are not checked)
#' - Samples are columns (same orientation as training)
#'
#' @family model-prediction
#' @export
#' @rdname TimeSignature-methods
#'
#' @examples
#' \dontrun{
#' # Train model (see train_timesignature examples)
#' model <- train_timesignature(expr, subject_ids, times)
#'
#' # Predict on new data
#' new_expr <- matrix(rnorm(100 * 10), nrow = 100)
#' predicted_times <- predict(model, new_expr)
#'
#' # Predict on training data
#' training_predictions <- predict(model, newdata = NULL)
#' }
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
setMethod("predict", "TimeSignature", function(object, newdata = NULL, ...) {
  # Check for glmnet
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Package 'glmnet' is required for prediction. Please install it with install.packages('glmnet')")
  }

  # If no new data provided, return predictions from cv.fit
  if (is.null(newdata)) {
    # Get predictions from cross-validation fit
    xy_pred <- predict(object@cv_fit, s = object@lambda, type = "response")

    # xy_pred is a 3D array: samples × responses × lambda
    # Extract the predictions for our lambda (3rd dimension = 1)
    xy_matrix <- xy_pred[, , 1]

    # Convert XY coordinates back to decimal time
    time_pred <- xy_to_decimal(xy_matrix)

    return(time_pred)
  }

  # Validate new data
  n_features_expected <- object@metadata$n_features
  if (nrow(newdata) != n_features_expected) {
    stop(sprintf(
      "newdata has %d features but model was trained on %d features",
      nrow(newdata), n_features_expected
    ))
  }

  # Transpose: glmnet expects samples × features
  newdata_t <- t(newdata)

  # Predict XY coordinates
  xy_pred <- predict(object@cv_fit, newx = newdata_t, s = object@lambda, type = "response")

  # xy_pred is a 3D array: samples × responses × lambda
  # Extract the predictions for our lambda
  xy_matrix <- xy_pred[, , 1]

  # Convert XY coordinates back to decimal time
  time_pred <- xy_to_decimal(xy_matrix)

  return(time_pred)
})
