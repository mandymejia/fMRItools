#' Carpetplot
#' 
#' Plot a matrix with \code{graphics::image}. For fMRI data, this is the 
#'  "carpetplot" or grayplot coined by (Power, 2017). The \code{graphics} and
#'  \code{grDevices} packages are required.
#' 
#' @param x The \eqn{T \times V} numeric data matrix, or a \code{"xifti"} object.
#'  In the plot, the \eqn{T} index will increase from left to right, and the 
#'  \eqn{V} will increase from top to bottom.
#' @param qcut Sets blackpoint at the \code{qcut} quantile, and the
#'  whitepoint at the \code{1-qcut} quantile. Default: \code{.1}. This is
#'  equivalent to setting the color range between the 10% and 90% quantiles.
#'  The quantiles are computed across the entire data matrix after any 
#'  centering or scaling. 
#' 
#'  Must be between 0 and .49. If \code{0} or \code{NULL}, do not 
#'  clamp the data values.
#' @param fname A \code{.pdf} (highly recommended) or \code{.png} file path
#'  to write the carpetplot to. If \code{NULL} (default), draw the plot on the
#'  current graphics device instead of writing a file.
#' @param center,scale Center and scale the data? If \code{x} is fMRI data 
#'  which has not otherwise been centered or scaled, it is recommended to center
#'  but not scale it (default).
#' @param colors \code{"gray255"} (default) will use a grayscale color ramp
#'  from black to white. Otherwise, this should be a character vector of
#'  color names to use. 
#' 
#'  Colors will be assigned from the lowest to the highest data value, after 
#'  any clamping of the data values by \code{qcut}.
#' @param sortSub If \code{x} is a \code{"xifti"} object with subcortical data,
#'  should the voxels be sorted by structure, in the order of the levels of
#'  the subcortical labels? Default: \code{TRUE}.
#' @param ... Additional arguments to \code{pdf} or \code{png}, such as width
#'  and height.
#' 
# @importFrom grDevices dev.off pdf png gray.colors
#' 
#' @importFrom stats quantile
#' @return \code{NULL}, invisibly. The plot is drawn on the current graphics
#'  device, or written to \code{fname}.
#' 
#' @section References:
#'  \itemize{
#'    \item{Power, J. D. A simple but useful way to assess fMRI scan qualities. NeuroImage 154, 150-158 (2017).}
#' }
#' 
#' @export
#' 
carpetplot <- function(
  x, qcut=.1, fname=NULL, center=TRUE, scale=FALSE, colors="gray255", sortSub=TRUE, ...){

  if (!requireNamespace("graphics", quietly = TRUE)) {
    stop("Package \"graphics\" needed. Please install it.", call. = FALSE)
  }
  if (!requireNamespace("grDevices", quietly = TRUE)) {
    stop("Package \"grDevices\" needed. Please install it.", call. = FALSE)
  }

  # Get T x V matrix.
  x <- as.matrix_ifti(x, sortSub=sortSub)

  # Center or scale.
  if (center | scale) { x <- scale(x, center=center, scale=scale) }

  # Orient correctly for `image`
  x <- x[,seq(ncol(x), 1),drop=FALSE]

  # Clamp to quantile cutoffs.
  if (!is.null(qcut)) {
    qcut <- as.numeric(qcut)
    if (qcut > 1e-8) {
      stopifnot(qcut < .49)
      # (Missing values are ignored, and left as they are: not colored.)
      qlim <- quantile(x, c(qcut, 1-qcut), na.rm=TRUE)
      x[] <- pmin(pmax(x, qlim[1]), qlim[2])
    }
  }

  # Check colors.
  if (identical(colors, "gray255")) { 
    colors <- grDevices::gray.colors(255, start=0, end=1)
  }

  # Check file name
  if (!is.null(fname)) {
    fname <- as.character(fname)
    ftype <- ifelse(endsWith(fname, ".png"), "png", "pdf")
    if (ftype == "pdf" && !endsWith(fname, ".pdf")) {
      fname <- paste0(fname, ".pdf")
    }

    switch(ftype, png=grDevices::png, pdf=grDevices::pdf)(fname, ...)
    # Close the file even if plotting fails.
    on.exit(grDevices::dev.off(), add=TRUE)
  }

  graphics::image(
    x, 
    axes=FALSE, frame.plot = FALSE, xlab="", ylab="", ann=FALSE, 
    useRaster=TRUE, col=colors
  )

  invisible(NULL)
}

#' Stacked carpetplot
#' 
#' Stacks carpetplots on top of one another, by joining the columns
#'  (locations) of the matrices. They must have the same number of rows
#'  (timepoints).
#' 
#' @param x_list List of data matrices
#' @param center,scale Center and scale the data? If \code{x} is fMRI data 
#'  which has not otherwise been centered or scaled, it is recommended to center
#'  but not scale it (default).
#' @param qcut Sets blackpoint at the \code{qcut} quantile, and the
#'  whitepoint at the \code{1-qcut} quantile. Default: \code{.1}. This is
#'  equivalent to setting the color range between the 10% and 90% quantiles.
#'  The quantiles are computed across the entire data matrix after any 
#'  centering or scaling. 
#' 
#'  Must be between 0 and .49. If \code{0} or \code{NULL}, do not 
#'  clamp the data values. The quantiles are computed separately for each
#'  matrix.
#' @param match_scale Match the scales of the carpetplots? Default: \code{TRUE}.
#' @param nsep Equivalent number of data locations for size of gap between
#'  carpetplots. Default: zero (no gap).
#' @param ... Additional arguments to \code{carpetplot}
#' @return \code{NULL}, invisibly
#' @export
carpetplot_stack <- function(x_list, center=TRUE, scale=FALSE, qcut=.1, match_scale=TRUE, nsep=0, ...){

  # [TO DO] check args
  args <- list(...)
  sortSub <- ifelse("sortSub" %in% names(args), args$sortSub, TRUE)

  x_list <- lapply(x_list, as.matrix_ifti, sortSub=sortSub)

  # Center or scale.
  if (center | scale) { 
    x_list <- lapply(x_list, scale, center=center, scale=scale)
  }

  # Clamp to quantile cutoffs.
  if (!is.null(qcut)) {
    qcut <- as.numeric(qcut)
    if (qcut > 1e-8) {
      stopifnot(qcut < .49)
      for (ii in seq(length(x_list))) {
        qlim <- quantile(x_list[[ii]], c(qcut, 1-qcut), na.rm=TRUE)
        x_list[[ii]][] <- pmin(pmax(x_list[[ii]], qlim[1]), qlim[2])
      }
    }
  }

  if (match_scale) {
    scale_cp <- function(x){
      q <- min(x, na.rm=TRUE); r <- max(x, na.rm=TRUE) - q
      # (A constant matrix is set to zero, rather than dividing by zero.)
      x[] <- if (r > 0) { (x[]-q)/r } else { x[] - q }
      x
    }
    x_list <- lapply(x_list, scale_cp)
  }
  xmax <- max(vapply(x_list, max, 0, na.rm=TRUE), na.rm=TRUE)

  if (nsep > 0) {
    x2 <- vector("list", length(x_list)*2 - 1)
    for (ii in seq(length(x2))) {
      if (ii %% 2 == 1) {
        x2[[ii]] <- x_list[[ceiling(ii/2)]]
      } else {
        x2[[ii]] <- matrix(xmax, nrow=nrow(x_list[[1]]), ncol=nsep)
      }
    }
    x2 <- do.call(cbind, x2)
  } else {
    x2 <- do.call(cbind, x_list)
  }

  carpetplot(x2, center=FALSE, scale=FALSE, qcut=0, ...)
}