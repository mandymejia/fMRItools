#' Pad 3D Array
#'
#' Pad a 3D array by a certain amount in each direction, along each dimension.
#'  This operation is like the opposite of cropping.
#'
#' @param x A 3D array, e.g.
#'  \code{unvec_vol(xifti$data$subcort, xifti$meta$subcort$mask)}.
#' @param padding A \eqn{3 \times 2} matrix indicating the number of
#'  slices to add at the beginning (first column) and end (second column) of
#'  each of dimension, e.g. \code{xifti$meta$subcort$mask_padding}.
#' @param fill Value to pad with. Default: \code{NA}.
#'
#' @return The padded array
#'
#' @export
#'
#' @examples
#' x <- array(seq(24), dim=c(2,3,4))
#' y <- pad_vol(x, array(1, dim=c(3,2)), 0)
#' stopifnot(all(dim(y) == dim(x)+2))
#' stopifnot(sum(y) == sum(x))
#' z <- crop_vol(y)$data
#' stopifnot(identical(dim(x), dim(z)))
#' stopifnot(max(abs(z - x))==0)
pad_vol <- function(x, padding, fill=NA){
  # Argument checks.
  stopifnot(length(dim(x)) == 3)
  stopifnot(length(dim(padding)) == 2)
  stopifnot(all(dim(padding) == c(3,2)))
  class(padding) <- "numeric"
  stopifnot(all(vapply(c(padding), is_integer, nneg=TRUE, TRUE)))
  stopifnot(length(fill) == 1)

  # Get dimensions of new array.
  new_dim <- unname(dim(x) + padding[,1] + padding[,2])

  # Get new array.
  y <- array(fill, dim=new_dim)
  y[
    seq(padding[1,1]+1, padding[1,1]+dim(x)[1]),
    seq(padding[2,1]+1, padding[2,1]+dim(x)[2]),
    seq(padding[3,1]+1, padding[3,1]+dim(x)[3])
  ] <- x
  y
}

#' @rdname pad_vol
#'
uncrop_vol <- function(x, padding, fill=NA){
  pad_vol(x, padding, fill)
}

#' Sum of each voxel's neighbors
#'
#' For each voxel in a 3D logical or numeric array, sum the values of the six
#'  neighboring voxels.
#'
#' Diagonal voxels are not considered adjacent, i.e. the voxel at (0,0,0) is not
#'  adjacent to the voxels at (1,1,0) or (1,1,1), although it is adjacent to
#'  (1,0,0).
#'
#' @param arr The 3D array.
#' @param pad In order to compute the sum, the array is temporarily padded along
#'  each edge with the value of \code{pad}. \code{0} (default) will mean that
#'  edge voxels reflect the sum of 3-5 neighbors whereas non-edge voxels reflect
#'  the sum of 6 neighbors. An alternative is to use a value of \code{NA} so
#'  that edge voxels are \code{NA}-valued because they did not have a complete
#'  set of six neighbors. Perhaps another option is to use \code{mean(arr)}.
#'
#' @return An array with the same dimensions as \code{arr}. Each voxel value
#'  will be the sum across the immediate neighbors. If \code{arr} was a logical
#'  array, this value will be between 0 and 6.
#'
#' @export
sum_neighbors_vol <- function(arr, pad=0){
  # Argument checks.
  stopifnot(length(dim(arr)) == 3)
  class(arr) <- "numeric"
  stopifnot(length(pad) == 1)

  # Pad array by one voxel at the start and end of each dim.
  arrPad <- pad_vol(arr, matrix(1, 3, 2), fill=pad)
  dPad <- dim(arrPad)
  # Look up, down, left, right, forward, behind (not diagonally)
  # (`drop=FALSE` to keep all three dimensions if any is of size one.)
  arrPad[1:(dPad[1]-2),2:(dPad[2]-1),2:(dPad[3]-1),drop=FALSE] +
    arrPad[3:(dPad[1]),2:(dPad[2]-1),2:(dPad[3]-1),drop=FALSE] +
    arrPad[2:(dPad[1]-1),1:(dPad[2]-2),2:(dPad[3]-1),drop=FALSE] +
    arrPad[2:(dPad[1]-1),3:(dPad[2]),2:(dPad[3]-1),drop=FALSE] +
    arrPad[2:(dPad[1]-1),2:(dPad[2]-1),1:(dPad[3]-2),drop=FALSE] +
    arrPad[2:(dPad[1]-1),2:(dPad[2]-1),3:(dPad[3]),drop=FALSE]
}

#' Erode 3D mask
#'
#' Erode a volumetric mask by a certain number of voxel layers. For each layer,
#'  any in-mask voxel adjacent to at least one out-of-mask voxel is removed
#'  from the mask.
#'
#' Diagonal voxels are not considered adjacent, i.e. the voxel at (0,0,0) is not
#'  adjacent to the voxels at (1,1,0) or (1,1,1), although it is adjacent to
#'  (1,0,0).
#'
#' @param vol The 3D array to erode. The mask to erode is defined by all values
#'  not in \code{out_of_mask_val}.
#' @param n_erosion The number of layers to erode the mask by. Default:
#'  \code{1}.
#' @param out_of_mask_val A voxel is not included in the mask if and only if its
#'  value is in this vector. The first value of this vector will be used to
#'  replace eroded voxels. Default: \code{NA}. If \code{vol} is simply a logical
#'  array with \code{TRUE} values for in-mask voxels, use
#'  \code{out_of_mask_val=FALSE}.
#'
#' @return The eroded \code{vol}. It is the same as \code{vol}, but eroded
#'  voxels are replaced with \code{out_of_mask_val[1]}. Voxels beyond the
#'  edges of the array count as in-mask, so an in-mask voxel on a face of the
#'  array is not eroded because of that face.
#'
#' @export
erode_mask_vol <- function(vol, n_erosion=1, out_of_mask_val=NA){
  # Argument checks.
  stopifnot(length(dim(vol)) == 3)
  stopifnot(is_integer(n_erosion, nneg=TRUE))
  if (n_erosion == 0) { return(vol) }

  # Erode.
  mask <- !array(vol %in% out_of_mask_val, dim=dim(vol))
  for (ii in seq(n_erosion)) {
    to_erode <- mask & (sum_neighbors_vol(mask, pad=1) < 6)
    mask[to_erode] <- FALSE
    vol[to_erode] <- out_of_mask_val[1]
  }
  vol
}

#' Dilate 3D mask
#'
#' Dilate a volumetric mask by a certain number of voxel layers. For each layer,
#'  any out-of-mask voxel adjacent to at least one in-mask voxel is added to the
#'  mask.
#'
#' Diagonal voxels are not considered adjacent, i.e. the voxel at (0,0,0) is not
#'  adjacent to the voxels at (1,1,0) or (1,1,1), although it is adjacent to
#'  (1,0,0).
#'
#' @param vol The 3D array to dilate. The mask to dilate is defined by all
#'  values not in \code{out_of_mask_val}.
#' @param n_dilate The number of layers to dilate the mask by. Default:
#'  \code{1}.
#' @param out_of_mask_val A voxel is not included in the mask if and only if its
#'  value is in this vector. Default: \code{NA}. If \code{vol} is simply a
#'  logical array with \code{TRUE} values for in-mask voxels, use
#'  \code{out_of_mask_val=FALSE}.
#' @param new_val Value for voxels newly added to the mask. Default: \code{1}.
#'  If \code{vol} is simply a logical array with \code{TRUE} values for
#'  in-mask voxels, use \code{new_val=TRUE}.
#'
#' @return The dilated \code{vol}. It is the same as \code{vol}, but dilated
#'  voxels are replaced with \code{new_val}.
#'
#' @export
dilate_mask_vol <- function(vol, n_dilate=1, out_of_mask_val=NA, new_val=1){
  # Argument checks.
  stopifnot(length(dim(vol)) == 3)
  stopifnot(is_integer(n_dilate, nneg=TRUE))
  stopifnot(is_1(new_val, "numeric") | is_1(new_val, "logical"))
  if (n_dilate == 0) { return(vol) }

  # Dilate.
  mask <- !array(vol %in% out_of_mask_val, dim=dim(vol))
  for (ii in seq(n_dilate)) {
    to_dilate <- (!mask) & (sum_neighbors_vol(mask, pad=0) > 0)
    mask[to_dilate] <- TRUE
    vol[to_dilate] <- new_val
  }
  vol
}

#' Convert coordinate list to 3D array
#'
#' Converts a sparse coordinate list to its non-sparse volumetric representation.
#'
#' @param coords The sparse coordinate list. Should be a \code{"data.frame"} or
#'  matrix with voxels along the rows and three or four columns. The first three
#'  columns should be integers indicating the spatial coordinates of the voxel.
#'  If the fourth column is present, it will be the value used for that voxel.
#'  If it is absent, the value will be \code{TRUE} or \code{1} if \code{fill}
#'  is not one of those values, and \code{FALSE} or \code{0} if \code{fill} is.
#'  The data type will be the same as that of \code{fill}. The fourth column
#'  must be logical or numeric.
#' @param fill Logical or numeric fill value for the volume. Default:
#'  \code{FALSE}.
#'
#' @return The volumetric data
#'
#' @export
#'
coordlist_to_vol <- function(coords, fill=FALSE){
  # Check arguments.
  stopifnot(length(fill) == 1)
  if (is.logical(fill)) {
    logical_vals <- TRUE
  } else if (is.numeric(fill)) {
    logical_vals <- FALSE
  } else { stop("Fill value must be logical or numeric.") }

  stopifnot(is.matrix(coords) || is.data.frame(coords))
  stopifnot(dim(coords)[2] %in% c(3,4))
  if (dim(coords)[2] == 3) {
    # The value for the listed voxels: TRUE/1, unless that is the fill value.
    fill_is_1 <- !is.na(fill) && (as.numeric(fill) == 1)
    val <- if (logical_vals) { !fill_is_1 } else { as.numeric(!fill_is_1) }
    coords <- cbind(coords, val)
  } else {
    if (any(coords[,4] == fill, na.rm=TRUE)) {
      warning("The fill value occurs in the data.")
    }
  }

  vol <- array(fill, dim=apply(coords[,1:3,drop=FALSE], 2, max, na.rm=TRUE))
  vol[as.matrix(coords[,1:3,drop=FALSE])] <- coords[,4]
  vol
}

#' Crop a 3D array
#'
#' Remove empty edge slices from a 3D array. A slice is empty if all of its
#'  values are zero or \code{NA}. Only the slices before the first non-empty
#'  slice and after the last non-empty slice of each dimension are removed:
#'  empty slices in between are kept, so that \code{\link{pad_vol}} with the
#'  returned \code{"padding"} restores the original dimensions.
#'
#' @param x The numeric or logical 3D array to crop.
#' @return A list of length two: \code{"data"}, the cropped 3D array, and
#'  \code{"padding"}, the number of slices removed from each edge of each
#'  dimension.
#'
#' @export
#'
crop_vol <- function(x) {
  # Argument checks.
  d <- length(dim(x))
  stopifnot(d == 3)
  nonempty <- !is.na(x) & (x != 0)
  if (!any(nonempty)) { stop("The array is empty.") }

  # For each dimension, get the first and last non-empty slice.
  padding <- matrix(NA, nrow=d, ncol=2)
  rownames(padding) <- c("i", "j", "k")
  keep <- vector("list", d)
  for (ii in seq(d)) {
    nonempty_slice <- which(apply(nonempty, ii, any))
    first_slice <- min(nonempty_slice)
    last_slice <- max(nonempty_slice)
    padding[ii,1] <- first_slice - 1
    padding[ii,2] <- dim(x)[ii] - last_slice
    keep[[ii]] <- seq(first_slice, last_slice)
  }

  # Crop. (`drop=FALSE` to keep all three dimensions if any is of size one.)
  x <- x[keep[[1]], keep[[2]], keep[[3]], drop=FALSE]

  list(data=x, padding=padding)
}

#' Get coordinates of each voxel in a mask
#'
#' Made for obtaining voxel locations in 3D space from the subcortical metadata
#'  of CIFTI data: the volumetric mask, the transformation matrix and the
#'  spatial units.
#'
#' @param mask 3D logical mask
#' @param trans_mat The \eqn{4 \times 4} affine transformation matrix from
#'  array indices to spatial coordinates, e.g.
#'  \code{xifti$meta$subcort$trans_mat}. As in the NIFTI and CIFTI formats, it
#'  applies to zero-based indices: the coordinates of the voxel at
#'  \code{mask[i,j,k]} are the first three entries of
#'  \code{trans_mat \%*\% c(i-1, j-1, k-1, 1)}.
#' @param trans_units Units for the spatial coordinates (optional).
#' @return A list: \code{coords}, a matrix with one row per \code{TRUE} voxel
#'  in \code{mask} (in the order of \code{which(mask)}) and three columns
#'  (x, y, and z); and \code{trans_units}.
#'
#' @export
#'
#' @examples
#' mask <- array(FALSE, dim=c(91, 109, 91))
#' mask[46, 64, 37] <- TRUE
#' # The 2 mm MNI affine. This voxel is the origin.
#' trans_mat <- rbind(c(-2,0,0,90), c(0,2,0,-126), c(0,0,2,-72), c(0,0,0,1))
#' vox_locations(mask, trans_mat, "mm")
vox_locations <- function(mask, trans_mat, trans_units=NULL){
  # Argument checks.
  stopifnot(is.logical(mask), length(dim(mask)) == 3)
  stopifnot(is.numeric(trans_mat), is.matrix(trans_mat), all(dim(trans_mat) == 4))

  # Zero-based indices, with a column of ones for the translation.
  ijk1 <- cbind(which(mask, arr.ind=TRUE) - 1, 1)
  coords <- tcrossprod(ijk1, trans_mat)[,seq(3),drop=FALSE]
  dimnames(coords) <- list(NULL, c("x", "y", "z"))
  list(coords = coords, trans_units = trans_units)
}

#' Convert vectorized data back to volume
#'
#' Un-applies a mask to vectorized data to yield its volumetric representation.
#'  The mask and data should have compatible dimensions: the number of rows in
#'  \code{dat} should equal the number of locations within the \code{mask}.
#'
#' @param dat Data matrix with locations along the rows and measurements along
#'  the columns. If only one set of measurements were made, this may be a
#'  vector.
#' @param mask Volumetric binary mask. \code{TRUE} indicates voxels inside the
#'  mask.
#' @param fill The value for locations outside the mask. Default: \code{NA}.
#'
#' @return The 3D or 4D unflattened volume array
#'
#' @export
#'
unvec_vol <- function(dat, mask, fill=NA) {

  # Check that dat is a vector or matrix.
  if (is.null(dim(dat))) { dat <- matrix(dat, ncol=1) }
  stopifnot(length(dim(dat)) == 2)
  dat <- as.matrix(dat)

  # Check that mask is numeric {0, 1} or logical, and is 3D.
  if (is.numeric(mask)) {
    mask_vals <- unique(as.vector(mask))
    stopifnot(length(mask_vals) <= 2)
    stopifnot(all(mask_vals %in% c(0,1)))
    mask <- array(as.logical(mask), dim=dim(mask))
  }
  stopifnot(length(dim(mask)) == 3)

  # Other checks.
  stopifnot(is.vector(fill) && length(fill)==1)
  stopifnot(sum(mask) == nrow(dat))

  # Make volume and fill.
  # Fill a voxels-by-measurements matrix in one assignment, then reshape it.
  #   (Much faster than extracting and re-assigning each 3D volume.)
  nM <- ncol(dat)
  vol <- matrix(fill, nrow=length(mask), ncol=nM)
  vol[which(mask),] <- dat
  dim(vol) <- if (nM==1) { dim(mask) } else { c(dim(mask), nM) }

  vol
}
