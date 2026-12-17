#' Convert CIFTI, NIFTI, or GIFTI input to \eqn{T \times V} matrix
#' 
#' Convert CIFTI, NIFTI, or GIFTI input to a \eqn{T \times V} matrix by 
#'  reading it in with the corresponding package and then separating the data
#'  from the metadata. Also works with the intermediate R objects created from
#'  reading these files: \code{"xifti"} objects from \code{ciftiTools}, 
#'  \code{"gifti"} objects from \code{gifti}, 
#'  \code{"nifti"} or \code{"niftiExtension"} objects from \code{oro.nifti}, and
#'  \code{"niftiImage"} objects from \code{RNifti}.
#'  
#'  For CIFTI files, only intents supported by \code{ciftiTools} are supported: 
#'  \code{dscalar}, \code{dtseries}, and \code{dlabel}. For NIFTI file or
#'  NIFTI-intermediate R objects, the data will be vectorized/masked. 
#'
#'  If \code{x} is the path to an RDS file, the object in the file is read in
#'  and converted.
#' 
#' @param x The object to coerce to a matrix
#' @param meta Return metadata too? Default: \code{FALSE}.
#' @param sortSub For CIFTI format input only. Sort subcortex by labels? 
#'  Default: \code{FALSE} (sort by array index).
#' @param TbyV Return the data matrix in \eqn{T \times V} form? Default:
#'  \code{TRUE}. If \code{FALSE}, return in \eqn{V \times T} form instead.
#'  Using this argument may be faster than transposing after the function call.
#'  (If \code{x} is a numeric matrix it is taken to be \eqn{T \times V}
#'  already, so it is returned as-is if \code{TbyV}, and transposed if not.)
#' @param verbose Print updates? Default: \code{FALSE}.
#' @param mask For NIFTI input only: the voxels to keep. A 3D logical or
#'  numeric array with the same spatial dimensions as \code{x} (the first three
#'  of \code{dim(x)}; trailing dimensions of length one are allowed), a NIFTI
#'  object, or a NIFTI file path. Numeric masks are \code{TRUE} where nonzero.
#'  Default: \code{NULL}, to keep the voxels which are not always zero or
#'  missing.
#' @param ... If \code{x} is a file path, additional arguments to the function
#'  used to read in \code{x} can be specified here. For example, if \code{x}
#'  is a path to a CIFTI file, \code{...} might specify which \code{idx} and
#'  \code{brainstructures} to read in.
#' 
#' @return If \code{!meta}, \code{x} as a matrix. If \code{meta}, a list of
#'  length two: the first entry is \code{x} as a matrix, and the second entry is 
#'  the metadata of \code{x}. 
#' 
#' @export
as.matrix_ifti <- function(
  x, meta=FALSE, sortSub=FALSE, TbyV=TRUE, verbose=FALSE, mask=NULL, ...) {

  x_meta <- NULL

  stopifnot(is_1(meta, "logical"))
  stopifnot(is_1(sortSub, "logical"))
  stopifnot(is_1(TbyV, "logical"))
  stopifnot(is_1(verbose, "logical"))

  # Get the format of `x`
  format <- infer_format_ifti(x)
  format2 <- format[2]; format <- format[1]

  # Formats which cannot be converted directly.
  if (is.na(format)) {
    stop(
      "Could not infer the format of `x`. It should be a CIFTI, GIFTI, or ",
      "NIFTI file path or object, a 4D array, or a numeric matrix."
    )
  }
  if (format == "RDS") {
    # Read the object in, and convert whatever it is.
    return(as.matrix_ifti(
      readRDS(x), meta=meta, sortSub=sortSub, TbyV=TbyV, verbose=verbose,
      mask=mask, ...
    ))
  }
  if (format %in% c("GIFTI2", "gifti2")) {
    stop(
      "`x` is a pair of GIFTI files or objects (left and right hemispheres). ",
      "Convert each one separately."
    )
  }

  if (!is.null(mask) && !(format %in% c("NIFTI", "nifti"))) {
    stop("`mask` can only be used with NIFTI data or a 4D array.")
  }

  # Handle CIFTI input.
  if (format %in% c("CIFTI", "xifti")) {
    # (Needed for a "xifti" object too, for its `as.matrix` method.)
    if (!requireNamespace("ciftiTools", quietly = TRUE)) {
      stop("Package \"ciftiTools\" needed to work with CIFTI data. Please install it", call. = FALSE)
    }
    if (format == "CIFTI") {
      x_readArgs <- list(...)
      if (!("brainstructures" %in% names(x_readArgs))) {
        x_readArgs$brainstructures <- ciftiTools::info_cifti(x)$cifti$brainstructures
      }
      x <- do.call(ciftiTools::read_cifti, c(list(x), x_readArgs))
    }
    if (sortSub && !is.null(x$data$subcort)) {
      x$data$subcort <- x$data$subcort[order(x$meta$subcort$labels),,drop=FALSE]
    }
    if (meta) {
      x_meta <- c(
        list(
          brainstructures_nV=lapply(x$data, nrow),
          sortSub=sortSub
        ), 
        x[names(x)[names(x)!="data"]]
      )
    }
    x <- as.matrix(x)
    if (TbyV) { x <- t(x) }

  # Handle GIFTI input.
  } else if (format %in% c("GIFTI", "gifti")) {
    if (!is.na(format2) && format2 == "surf") { stop(
      "`x` represents surface geometry data, not BOLD/fMRI data."
    ) }
    if (format == "GIFTI") {
      if (!requireNamespace("gifti", quietly = TRUE)) {
        stop("Package \"gifti\" needed to read `x`. Please install it", call. = FALSE)
      }
      x <- gifti::read_gifti(x)
    }
    if (meta) {
      x_meta <- x[names(x)[names(x)!="data"]]
    }
    x <- do.call(cbind, x$data) # V x T
    if (TbyV) { x <- t(x) }
    if (verbose) {cat("GIFTI dimensions:\n"); print(dim(x))}

  # Handle NIFTI input.
  } else if (format %in% c("NIFTI", "nifti")) {
    if (format == "NIFTI") {
      x <- read_nifti(x)
    }
    if (length(dim(x)) != 4) {
      stop(
        "NIFTI data should be 4D (three spatial dimensions and time), but `x` ",
        "has ", length(dim(x)), " dimensions."
      )
    }
    if (is.null(mask)) {
      if (verbose) {cat("Masking NIFTI by removing locations with constant zero, NA, or NaN.\n")}
      # In the mask: voxels with at least one value that is not zero or missing.
      mask <- rowSums(!is.na(x) & (x != 0), dims=3) > 0
    } else {
      mask <- validate_vol_mask(mask, dim(x)[seq(3)])
    }
    if (meta) {
      x_meta <- list(mask=mask, attributes=attributes(x))
    }
    x <- matrix(x[rep(mask, dim(x)[4])], ncol=dim(x)[4]) # V x T
    if (TbyV) { x <- t(x) }
    if (verbose) {cat("NIFTI dimensions:\n"); print(dim(x))}

  # Handle a data matrix, which is expected to be T x V already.
  } else if (format %in% "data") {
    if (!TbyV) { x <- t(x) }
  }

  if (meta) {
    list(data=x, meta=x_meta)
  } else {
    x
  }
}
#' Validate a volumetric mask
#'
#' Reads a mask in if it is a file path, and checks that it is a 3D logical or
#'  numeric array with the expected dimensions.
#'
#' @param mask A 3D logical or numeric array, a NIFTI object, or a NIFTI file
#'  path. Numeric masks are \code{TRUE} where nonzero. Trailing dimensions of
#'  length one are dropped.
#' @param dims The expected dimensions of \code{mask}: a length-3 vector.
#'
#' @return The mask, as a 3D logical array.
#'
#' @keywords internal
validate_vol_mask <- function(mask, dims){
  if (is.character(mask) && length(mask)==1) {
    if (!grepl("\\.nii(\\.gz)?$", mask)) {
      stop("`mask` should be a NIFTI file, if a file path.")
    }
    mask <- read_nifti(mask)
  }
  # `oro.nifti` objects are S4 objects which hold the array in `.Data`.
  if (isS4(mask)) { mask <- mask@.Data }
  dm <- dim(mask)
  if (length(dm) > 3 && all(dm[-seq(3)] == 1)) { dm <- dm[seq(3)] }
  if (!(is.logical(mask) || is.numeric(mask)) || length(dm) != 3 ||
    any(dm != dims)) {
    stop(
      "`mask` should be a 3D array with the same spatial dimensions as the ",
      "data, ", paste(dims, collapse=" x "), ". ",
      if (length(dm) > 0) {
        paste0("`mask` has dimensions ", paste(dm, collapse=" x "), ".")
      } else {
        "`mask` has no dimensions."
      }
    )
  }
  if (anyNA(mask)) { stop("`mask` has missing values.") }
  mask <- array(as.vector(mask != 0), dim=dm)
  if (!any(mask)) { stop("`mask` is empty.") }
  mask
}
