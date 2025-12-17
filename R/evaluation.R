#' Evaluation Metrics for Circular Time Predictions
#'
#' Functions for computing prediction errors that correctly handle
#' the circular nature of 24-hour time.
#'
#' @name evaluation
NULL

#' Calculate unsigned circular time error
#'
#' Computes the absolute prediction error for circular time, taking the
#' shorter path around the 24-hour clock.
#'
#' @param true_times Numeric vector of true times in decimal 24-hour format
#' @param pred_times Numeric vector of predicted times in decimal 24-hour format
#' @param ... Additional arguments (currently unused)
#'
#' @return Numeric vector of unsigned errors in hours (0-12)
#'
#' @details
#' Standard error metrics (|pred - true|) fail for circular time because
#' they don't account for wrap-around at midnight. For example:
#' - True time: 23:00, Predicted: 01:00
#' - Linear error: |1 - 23| = 22 hours (wrong!)
#' - Circular error: min(22, 24-22) = 2 hours (correct!)
#'
#' This function always returns the shorter angular distance around the clock.
#' Maximum possible error is 12 hours (completely opposite times).
#'
#' @family evaluation
#' @export
#'
#' @examples
#' # No wrap-around: standard case
#' time_error(true_times = 10, pred_times = 12)  # Returns 2
#'
#' # Wrap-around at midnight
#' time_error(true_times = 23, pred_times = 1)   # Returns 2 (not 22!)
#' time_error(true_times = 1, pred_times = 23)   # Returns 2 (symmetric)
#'
#' # Exactly opposite (maximum error)
#' time_error(true_times = 0, pred_times = 12)   # Returns 12
#'
#' # Vector input
#' time_error(
#'   true_times = c(0, 6, 12, 18, 23),
#'   pred_times = c(1, 7, 13, 19, 1)
#' )
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
time_error <- function(true_times, pred_times, ...) {
  # Ensure values are in [0, 24) range
  pred_times <- pred_times %% 24
  true_times <- true_times %% 24

  # Absolute difference
  time_diffs <- abs(pred_times - true_times)

  # Take shorter path around circle
  time_diffs <- pmin(time_diffs, 24 - time_diffs)

  return(time_diffs)
}

#' Calculate signed circular time error
#'
#' Computes the signed prediction error for circular time, preserving
#' the direction of the error (early vs late).
#'
#' @param true_times Numeric vector of true times in decimal 24-hour format
#' @param pred_times Numeric vector of predicted times in decimal 24-hour format
#' @param ... Additional arguments (currently unused)
#'
#' @return Numeric vector of signed errors in hours (-12 to +12)
#'
#' @details
#' Returns pred - true, adjusted for circular wrap-around:
#' - Positive: prediction is later than true time
#' - Negative: prediction is earlier than true time
#' - Range: (-12, +12] hours
#'
#' For errors > 12 hours, the function adjusts to use the shorter path
#' around the clock and flips the sign accordingly.
#'
#' **Examples of wrap-around adjustment:**
#' - True: 23:00, Pred: 01:00 → Raw diff = -22, Adjusted = +2 (2h late)
#' - True: 01:00, Pred: 23:00 → Raw diff = +22, Adjusted = -2 (2h early)
#'
#' @family evaluation
#' @export
#'
#' @examples
#' # No wrap-around
#' time_error_signed(true_times = 10, pred_times = 12)  # +2 (2h late)
#' time_error_signed(true_times = 12, pred_times = 10)  # -2 (2h early)
#'
#' # Wrap-around at midnight
#' time_error_signed(true_times = 23, pred_times = 1)   # +2 (2h late)
#' time_error_signed(true_times = 1, pred_times = 23)   # -2 (2h early)
#'
#' # Edge case: exactly 12 hours apart (ambiguous, returns +12)
#' time_error_signed(true_times = 0, pred_times = 12)   # +12
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
time_error_signed <- function(true_times, pred_times, ...) {
  # Ensure values are in [0, 24) range
  pred_times <- pred_times %% 24
  true_times <- true_times %% 24

  # Signed difference
  time_diffs <- pred_times - true_times

  # Adjust for wrap-around
  # If error > 12h, we went the long way around the clock
  # Subtract 24 to get the shorter (negative) path
  time_diffs[time_diffs > 12] <- time_diffs[time_diffs > 12] - 24

  # If error < -12h, we went the long way in the other direction
  # Add 24 to get the shorter (positive) path
  time_diffs[time_diffs < -12] <- time_diffs[time_diffs < -12] + 24

  return(time_diffs)
}

#' Evaluate TimeSignature predictions
#'
#' Comprehensive evaluation of prediction accuracy using multiple metrics
#' that account for circular time.
#'
#' @param true_times Numeric vector of true times in decimal 24-hour format
#' @param pred_times Numeric vector of predicted times in decimal 24-hour format
#'
#' @return List containing:
#'   \item{mae}{Mean absolute error (hours)}
#'   \item{rmse}{Root mean squared error (hours)}
#'   \item{median_error}{Median absolute error (hours)}
#'   \item{errors}{Vector of individual unsigned errors}
#'   \item{signed_errors}{Vector of individual signed errors}
#'
#' @details
#' All metrics use circular distance (via \code{\link{time_error}}) to
#' correctly handle wrap-around at midnight.
#'
#' **Interpretation:**
#' - MAE: Average prediction error
#' - RMSE: Root mean squared error (penalizes large errors more heavily)
#' - Median: Robust measure of central tendency (less sensitive to outliers)
#'
#' @importFrom stats median
#' @family evaluation
#' @export
#'
#' @examples
#' true <- c(0, 6, 12, 18, 23)
#' pred <- c(1, 7, 13, 19, 1)
#'
#' results <- evaluate_predictions(true, pred)
#' print(results$mae)    # Mean absolute error
#' print(results$rmse)   # Root mean squared error
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
evaluate_predictions <- function(true_times, pred_times) {
  # Calculate errors
  unsigned_errors <- time_error(true_times, pred_times)
  signed_errors <- time_error_signed(true_times, pred_times)

  # Summary metrics
  mae <- mean(unsigned_errors, na.rm = TRUE)
  rmse <- sqrt(mean(unsigned_errors^2, na.rm = TRUE))
  median_err <- stats::median(unsigned_errors, na.rm = TRUE)

  # Return comprehensive results
  results <- list(
    mae = mae,
    rmse = rmse,
    median_error = median_err,
    errors = unsigned_errors,
    signed_errors = signed_errors,
    n = length(true_times)
  )

  class(results) <- "timesignature_evaluation"
  return(results)
}

#' Print method for evaluation results
#'
#' @param x A timesignature_evaluation object
#' @param ... Additional arguments (ignored)
#'
#' @export
print.timesignature_evaluation <- function(x, ...) {
  cat("TimeSignature Prediction Evaluation\n")
  cat("====================================\n\n")
  cat(sprintf("n = %d predictions\n\n", x$n))
  cat(sprintf("MAE:          %.2f hours\n", x$mae))
  cat(sprintf("RMSE:         %.2f hours\n", x$rmse))
  cat(sprintf("Median error: %.2f hours\n", x$median_error))
  invisible(x)
}
