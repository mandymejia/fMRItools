#' Bandstop filter
#' 
#' Filter out frequencies within a given range using a Chebyshev Type II 
#'  stopband. Essentially a convenience wrapper for the 
#'  \code{\link[gsignal]{cheby2}} function: a second-order filter is designed
#'  and applied forward and backward (\code{\link[gsignal]{filtfilt}}), so
#'  that there is no phase shift.
#' 
#' @param X A numeric matrix, with each column being a timeseries to apply
#'  the stopband filter. For fMRI data, \code{X} should be \code{T} timepoints
#'  by \code{V} brain locations. A vector is treated as a single timeseries.
#'  At least six timepoints are required. Missing values are not supported:
#'  they spread to the whole timeseries.
#' @param TR The time step between adjacent rows of \code{X}, in seconds
#' @param f1,f2 The frequency limits for the filter, in Hz. \code{f1 < f2},
#'  and \code{f2} must be less than the Nyquist frequency, \code{1/(2*TR)}.
#' @param Rs The minimum attenuation in the stopband, in dB. Default:
#'  \code{20}.
#' 
#' @return The filtered data, a numeric matrix with the dimensions of \code{X}.
#' @export
#' 
#' @examples
#' if (requireNamespace("gsignal", quietly=TRUE)) {
#'  X = cbind(arima.sim(n=100, list(ar=.6)), arima.sim(n=100, list(ar=.6)))
#'  Y = bandstop_filter(X, .72, .31, .43)
#' }
bandstop_filter <- function(X, TR, f1, f2, Rs=20){

  if (!requireNamespace("gsignal", quietly = TRUE)) {
    stop("Package \"gsignal\" needed for bandstop filter.", call. = FALSE)
  }

  # Plain numeric matrix. (A vector is one timeseries. Also handles a
  #   data.frame, and drops the attributes of a "ts" object.)
  X <- as.matrix(X)
  stopifnot(is.numeric(X))
  X <- matrix(as.numeric(X), nrow=nrow(X), dimnames=dimnames(X))
  stopifnot(nrow(X)>5)
  stopifnot(is_posNum(TR))
  stopifnot(is_posNum(f1))
  stopifnot(is_posNum(f2))
  stopifnot(f1 < f2)
  if (f2 >= 1/(2*TR)) {
    stop(
      "`f2` (", f2, " Hz) must be less than the Nyquist frequency, ",
      "1/(2*TR) = ", signif(1/(2*TR), 4), " Hz."
    )
  }

  nf <- c(f1, f2) * TR * 2
  nfilt <- gsignal::cheby2(2, Rs=Rs, w=nf, type="stop")
  gsignal::filtfilt(nfilt, X)
}