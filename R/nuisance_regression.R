#' Nuisance regression
#'
#' Performs nuisance regression. Important note: the data and design matrix must
#'  both be centered, or an intercept must be included in the design matrix.
#'
#' @param Y The \eqn{T \times V} or \eqn{V \times T} data. The orientation
#'  is determined by which dimension matches the number of rows of
#'  \code{design}: if both do (a square \code{Y}), it is taken to be
#'  \eqn{T \times V}.
#' @param design The \eqn{T \times Q} matrix of nuisance regressors. It does
#'  not need to be full rank: redundant columns are handled.
#'
#' @return The data after nuisance regression, in the orientation of
#'  \code{Y}.
#' 
#' @export
#' 
#' @examples 
#' Y <- matrix(rnorm(700), nrow=100)
#' design <- cbind(seq(100), 1)
#' nuisance_regression(Y, design)
nuisance_regression <- function(Y, design){
  # # Old, less efficient version.
  # Z <- design
	# if(nrow(Y) != nrow(Z)) stop('Y and Z must have same number of rows')
 	# invZtZ <- solve(t(Z) %*% Z)  #(Z'Z)^{-1}
	# betahat <- invZtZ %*% t(Z) %*% Y #(Z'Z)^{-1} Z'Y
	# return(Y - Z %*% betahat)

  Y <- as.matrix(Y); design <- as.matrix(design)
  # Project out the column space of the design without forming the T x T
  #  hat matrix.
  Qd <- hat_Q(design)
  if (nrow(Y)==nrow(design)) {
    return(Y - Qd %*% crossprod(Qd, Y))
  } else if (ncol(Y)==nrow(design)) {
    return(Y - tcrossprod(Y %*% Qd, Qd))
  } else {
    stop("Y and design are not of compatible dimensions.")
  }
}