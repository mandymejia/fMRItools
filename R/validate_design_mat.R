#' Validate design matrix
#' 
#' Coerces \code{design} to a numeric matrix, and optionally checks that the
#'  number of rows is as expected. Sets constant-valued columns to 1, and scales
#'  all other columns (centers each on its mean and divides it by its standard
#'  deviation). Note that every constant column is set to 1, including a
#'  column of zeros. Missing or infinite values are an error.
#' 
#' @param design The design matrix: a numeric matrix, data.frame, or vector
#'  (a single column). Can also be \code{1} for an intercept only, if
#'  \code{T_} is provided.
#' @param T_ the expected number of rows in \code{design}. Default:
#'  \code{NULL} (no expected value to validate).
#' 
#' @return The (modified) design matrix
#' 
#' @export
validate_design_mat <- function(design, T_=NULL) {
  if (identical(design, 1) && !is.null(T_)) { design <- matrix(1, nrow=T_) }
  # `as.matrix` first, so that a data.frame is accepted.
  design <- as.matrix(design)
  if (!(is.numeric(design) || is.logical(design))) {
    stop("`design` must be numeric.")
  }
  storage.mode(design) <- "double"
  if (!all(is.finite(design))) {
    stop("`design` has missing or infinite values.")
  }
  if (!is.null(T_)) { stopifnot(nrow(design) == T_) }
  # Set constant columns (intercept regressor) to 1, and scale the other columns.
  design_const_mask <- vapply(
    seq_len(ncol(design)), function(ii){ is_constant(design[,ii]) }, FALSE
  )
  design[,design_const_mask] <- 1
  if (any(!design_const_mask)) {
    design[,!design_const_mask] <- scale(design[,!design_const_mask,drop=FALSE])
  }
  design
}
