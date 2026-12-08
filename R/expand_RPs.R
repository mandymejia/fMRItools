#' Expand realignment parameters (RPs)
#'
#' Compute the squares, differences, and square differences of each RP
#'  timeseries.
#'
#' @param RPs A \eqn{T \times N} numeric matrix, where \eqn{T} is the number of
#'  timepoints and \eqn{N} is the number of RPs (typically six) to expand.
#' @return A \eqn{T \times 4N} numeric matrix, with the first \eqn{N} columns
#'  being the original \code{RPs}, the next \eqn{N} being the differences,
#'  the next \eqn{N} being the squares, and the last \eqn{N} being the
#'  squared differences. The differences are backward differences, with zero
#'  for the first timepoint. If \code{RPs} has column names, the new columns
#'  are named with the suffixes \code{"_d"}, \code{"_sq"}, and
#'  \code{"_d_sq"}.
#'
#' @export
#'
expand_RPs <- function(RPs) {
  RPs <- as.matrix(RPs)
  stopifnot(is.numeric(RPs))
  diffs <- rbind(0, diff(RPs))
  out <- cbind(RPs, diffs, RPs^2, diffs^2)
  # Unique column names, if `RPs` had column names.
  if (!is.null(colnames(RPs))) {
    colnames(out) <- paste0(
      rep(colnames(RPs), 4),
      rep(c("", "_d", "_sq", "_d_sq"), each=ncol(RPs))
    )
  }
  out
}
