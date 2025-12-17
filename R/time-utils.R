#' Time Conversion Utilities
#'
#' Functions for converting between different time representations.
#' TimeSignature uses circular encoding (sine/cosine) to handle the
#' cyclical nature of 24-hour time.
#'
#' @name time-utils
NULL

#' Convert time to decimal 24-hour format
#'
#' Converts various time formats to decimal 24-hour time (e.g., 14.5 = 2:30 PM).
#'
#' @param time Time in one of several formats:
#'   - Numeric: assumed to already be in decimal 24-hour format
#'   - Character: "%H:%M" format (e.g., "14:30")
#'   - POSIXct/POSIXt: date-time object
#'
#' @return Numeric vector of times in decimal 24-hour format (0-24)
#'
#' @details
#' **Important limitations:**
#' - 12-hour formats (e.g., "2:30 PM") are NOT supported and will fail
#' - Character input must be in "%H:%M" format (24-hour clock)
#' - Minutes without hours (e.g., "30") will be interpreted as 30:00 (invalid)
#'
#' @family time-utils
#' @export
#'
#' @examples
#' # Numeric input (already decimal)
#' time_to_decimal(14.5)  # Returns 14.5
#'
#' # Character input (24-hour format)
#' time_to_decimal("14:30")  # Returns 14.5
#' time_to_decimal("2:30")   # Returns 2.5 (2:30 AM, not PM!)
#'
#' # Vector input
#' time_to_decimal(c("08:00", "12:30", "18:45"))
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
time_to_decimal <- function(time) {
  if (any(c("POSIXct", "POSIXt") %in% class(time))) {
    # If we have POSIX input, convert to string to meet downstream assumptions
    time <- strftime(time, "%H:%M")
  }

  if (is.numeric(time)) {
    # Assumption: if input is numeric, it's already decimal 24h time
    dectime <- time
  } else {
    # Assumption: otherwise we have times in %H:%M string format
    # Note: 2:30PM will fail! Must be 24-hour format "14:30"
    hr_min <- strsplit(as.character(time), ":")
    hr <- as.numeric(sapply(hr_min, `[`, 1))
    min <- as.numeric(sapply(hr_min, `[`, 2))
    min[is.na(min)] <- 0
    dectime <- hr + min / 60
  }

  return(dectime)
}

#' Convert time to angle (radians)
#'
#' Converts time to angle in radians for circular representation.
#' 24 hours maps to 2π radians (full circle).
#'
#' @param time Time in any format accepted by \code{\link{time_to_decimal}}
#'
#' @return Numeric vector of angles in radians (0 to 2π)
#'
#' @family time-utils
#' @export
#'
#' @examples
#' time_to_angle(0)    # 0 radians (midnight)
#' time_to_angle(6)    # π/2 radians (6 AM)
#' time_to_angle(12)   # π radians (noon)
#' time_to_angle(18)   # 3π/2 radians (6 PM)
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
time_to_angle <- function(time) {
  dectime <- time_to_decimal(time)
  time_angle <- (dectime %% 24) * 2 * pi / 24
  return(time_angle)
}

#' Convert time to XY coordinates on unit circle
#'
#' Converts time to (X, Y) coordinates on the unit circle using
#' sine and cosine. This circular encoding is the key to TimeSignature's
#' approach: it allows elastic net regression to predict both coordinates
#' simultaneously, naturally handling the cyclical nature of time.
#'
#' @param time Time in any format accepted by \code{\link{time_to_decimal}}
#'
#' @return Matrix with two columns:
#'   - timeX: sine component (X coordinate)
#'   - timeY: cosine component (Y coordinate)
#'
#' @details
#' The transformation is:
#' - angle = (time / 24) * 2π
#' - X = sin(angle)
#' - Y = cos(angle)
#'
#' This ensures midnight (00:00) and midnight (24:00) map to the same point,
#' and times close to midnight are close in the XY space.
#'
#' @family time-utils
#' @export
#'
#' @examples
#' # Midnight maps to (0, 1)
#' time_to_xy(0)
#'
#' # 6 AM maps to (1, 0)
#' time_to_xy(6)
#'
#' # Multiple times
#' time_to_xy(c(0, 6, 12, 18))
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
time_to_xy <- function(time) {
  angle <- time_to_angle(time)
  xy_time <- zapsmall(cbind(
    timeX = sin(angle),
    timeY = cos(angle)
  ))
  return(xy_time)
}

#' Convert XY coordinates back to decimal time
#'
#' Inverse transformation of \code{\link{time_to_xy}}. Converts (X, Y)
#' coordinates on the unit circle back to decimal 24-hour time using atan2.
#'
#' @param xy_time Matrix or data frame with two columns:
#'   - First column: X coordinates (sine component)
#'   - Second column: Y coordinates (cosine component)
#'
#' @return Numeric vector of times in decimal 24-hour format (0-24)
#'
#' @details
#' Uses atan2(X, Y) to compute the angle, then converts to hours:
#' time = (atan2(X, Y) mod 2π) * (24 / 2π)
#'
#' @family time-utils
#' @export
#'
#' @examples
#' # Round trip conversion
#' xy <- time_to_xy(c(0, 6, 12, 18))
#' xy_to_decimal(xy)  # Returns original times
#'
#' # Manual XY input
#' xy_to_decimal(cbind(X = 0, Y = 1))  # Returns 0 (midnight)
#' xy_to_decimal(cbind(X = 1, Y = 0))  # Returns 6 (6 AM)
#'
#' @references Braun et al. (2018) PNAS 115(12):E2765-E2774
xy_to_decimal <- function(xy_time) {
  (atan2(xy_time[, 1], xy_time[, 2]) %% (2 * pi)) * (24 / (2 * pi))
}
