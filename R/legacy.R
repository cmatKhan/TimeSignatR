#' Legacy Functions (Deprecated)
#'
#' These functions maintain backward compatibility with the original
#' TimeStampFns.R implementation. All are deprecated and will be removed
#' in a future version. Please use the new snake_case functions instead.
#'
#' @name legacy-functions
NULL

#' @title time2dectime (Deprecated)
#' @description Deprecated. Use \code{\link{time_to_decimal}} instead.
#' @param time Time values
#' @return Decimal time values
#' @export
#' @keywords internal
time2dectime <- function(time) {
  .Deprecated("time_to_decimal")
  time_to_decimal(time)
}

#' @title time2angle (Deprecated)
#' @description Deprecated. Use \code{\link{time_to_angle}} instead.
#' @param time Time values
#' @return Angle in radians
#' @export
#' @keywords internal
time2angle <- function(time) {
  .Deprecated("time_to_angle")
  time_to_angle(time)
}

#' @title time2XY (Deprecated)
#' @description Deprecated. Use \code{\link{time_to_xy}} instead.
#' @param time Time values
#' @return Matrix of XY coordinates
#' @export
#' @keywords internal
time2XY <- function(time) {
  .Deprecated("time_to_xy")
  time_to_xy(time)
}

#' @title XY2dectime (Deprecated)
#' @description Deprecated. Use \code{\link{xy_to_decimal}} instead.
#' @param XYtime Matrix of XY coordinates
#' @return Decimal time values
#' @export
#' @keywords internal
XY2dectime <- function(XYtime) {
  .Deprecated("xy_to_decimal")
  xy_to_decimal(XYtime)
}

#' @title recalibrateExprs (Deprecated)
#' @description Deprecated. Use \code{\link{recalibrate_expression}} instead.
#' @param exprMat Expression matrix (genes × samples)
#' @param subjectIDs Subject identifiers
#' @return Recalibrated expression matrix
#' @export
#' @keywords internal
recalibrateExprs <- function(exprMat, subjectIDs) {
  .Deprecated("recalibrate_expression")
  recalibrate_expression(exprMat, subjectIDs)
}

#' @title trainTimeStamp (Deprecated)
#' @description Deprecated. Use \code{\link{train_timesignature}} instead.
#'
#' @param expr Expression matrix (genes × samples)
#' @param subjIDs Subject identifiers
#' @param times Sample times
#' @param trainFrac Fraction of subjects for training (default 0.5)
#' @param a Alpha parameter for elastic net (default 0.5)
#' @param s Lambda parameter (default NULL for cv.min)
#' @param plot Whether to plot results (default FALSE, ignored in new version)
#' @param recalib Whether to recalibrate expression (default FALSE)
#' @param ... Additional arguments passed to cv.glmnet
#'
#' @return A list with components for backward compatibility:
#'   \item{train}{Logical vector indicating training samples}
#'   \item{cv.fit}{Cross-validated glmnet model}
#'   \item{coef}{Matrix of coefficients}
#'   \item{pred}{Predicted times for all samples}
#'
#' @export
#' @keywords internal
trainTimeStamp <- function(expr, subjIDs, times,
                          trainFrac = 0.5, a = 0.5, s = NULL,
                          plot = FALSE, recalib = FALSE, ...) {
  .Deprecated("train_timesignature")

  # Train using new function
  model <- train_timesignature(
    expression = expr,
    subject_ids = subjIDs,
    times = times,
    train_fraction = trainFrac,
    alpha = a,
    lambda = s,
    recalibrate = recalib,
    ...
  )

  # Get predictions for all samples (training data)
  # Need to reconstruct the full data
  if (recalib) {
    x_data <- t(recalibrate_expression(expr, subjIDs))
  } else {
    x_data <- t(expr)
  }

  # Determine which samples were in training set
  is_train <- subjIDs %in% model@train_subjects

  # Get predictions using the cv.fit directly (same as original behavior)
  y_data <- time_to_xy(times)
  xy_pred <- predict(model@cv_fit, newx = x_data, s = model@lambda, type = "response")
  time_pred <- xy_to_decimal(xy_pred[, , 1])

  # Return in original format for compatibility
  result <- list(
    train = is_train,
    cv.fit = model@cv_fit,
    coef = model@coefficients,
    pred = time_pred
  )

  # Note: plot parameter is ignored in new version
  # Users should use plot(model) or plotting functions separately
  if (plot) {
    warning("plot parameter is deprecated. Use plot() or plotting functions separately.")
  }

  return(result)
}

#' @title predTimeStamp (Deprecated)
#' @description Deprecated. Use \code{predict(model, newdata)} instead.
#'
#' @param timestamp A TimeSignature model or legacy list from trainTimeStamp
#' @param newx Optional new expression data (genes × samples). If NULL, returns
#'   training predictions.
#' @param s Lambda value (default is timestamp$cv.fit$lambda.min)
#'
#' @return Numeric vector of predicted times
#'
#' @export
#' @keywords internal
predTimeStamp <- function(timestamp, newx = NULL, s = NULL) {
  .Deprecated("predict")

  # Handle both new TimeSignature objects and old list format
  if (inherits(timestamp, "TimeSignature")) {
    # New S4 object
    if (is.null(newx)) {
      return(predict(timestamp))
    } else {
      return(predict(timestamp, newdata = newx))
    }
  } else {
    # Old list format from trainTimeStamp
    if (is.null(s)) {
      s <- timestamp$cv.fit$lambda.min
    }

    if (is.null(newx)) {
      # Return stored predictions
      return(timestamp$pred)
    } else {
      # Predict on new data
      newx_t <- t(newx)
      xy_pred <- predict(timestamp$cv.fit, newx = newx_t, s = s, type = "response")
      time_pred <- xy_to_decimal(xy_pred[, , 1])
      return(time_pred)
    }
  }
}

#' @title timeErr (Deprecated)
#' @description Deprecated. Use \code{\link{time_error}} instead.
#' @param trueTimes True time values
#' @param predTimes Predicted time values
#' @param ... Additional arguments
#' @return Unsigned error values
#' @export
#' @keywords internal
timeErr <- function(trueTimes, predTimes, ...) {
  .Deprecated("time_error")
  time_error(trueTimes, predTimes, ...)
}

#' @title timeErrSigned (Deprecated)
#' @description Deprecated. Use \code{\link{time_error_signed}} instead.
#' @param trueTimes True time values
#' @param predTimes Predicted time values
#' @param ... Additional arguments
#' @return Signed error values
#' @export
#' @keywords internal
timeErrSigned <- function(trueTimes, predTimes, ...) {
  .Deprecated("time_error_signed")
  time_error_signed(trueTimes, predTimes, ...)
}

# Note: Plotting functions (errplot, tolplot, predplot) will be implemented
# in a future phase with ggplot2 versions. For now, the base R versions
# from TimeStampFns.R can be sourced separately if needed for reproduction.
