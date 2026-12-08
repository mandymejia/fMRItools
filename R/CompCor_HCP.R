#' Get NIFTI ROI masks
#'
#' Get NIFTI ROI masks
#'
#' @param nii_labels \eqn{I} by \eqn{J} by \eqn{K} NIFTI object or array (or
#'  file path to the NIFTI) which contains the corresponding labels to each
#'  voxel in \code{nii}. Values should be according to this table:
#'  https://surfer.nmr.mgh.harvard.edu/fswiki/FsTutorial/AnatomicalROI/FreeSurferColorLUT
#'  In the HCP, the corresponding file is "ROIs/wmparc.2.nii.gz".
#' @param ROI_noise A list of numeric vectors. Each entry should represent
#'  labels in \code{nii_labels} belonging to a single noise ROI, named by that
#'  entry's name. Or, this can be a character vector of at least one of the
#'  following: \code{"wm_cort"} (cortical white matter), \code{"wm_cblm"}
#'  (cerebellar white matter), \code{"csf"} (cerebrospinal fluid). In the
#'  latter case, these labels will be used:
#'
#'  \describe{
#'    \item{\code{"wm_cort"}}{\code{c(3000:4035, 5001, 5002, 251:255)}}
#'    \item{\code{"wm_cblm"}}{\code{c(7, 46)}}
#'    \item{\code{"csf"}}{\code{c(4, 5, 14, 15, 24, 31, 43, 44, 63, 72, 250)}}
#'  }
#'
#'  These default ROIs are based on this forum post:
#'  https://www.mail-archive.com/hcp-users@humanconnectome.org/msg00931.html
#'
#'  Default: \code{c("wm_cort", "csf")}
#' @return The ROIs
#' @keywords internal
#'
get_NIFTI_ROI_masks <- function(nii_labels, ROI_noise=c("wm_cort", "csf")){
  # Read NIFTI labels file.
  if (is.character(nii_labels)) {
    nii_labels <- read_nifti(nii_labels)
  }
  stopifnot(length(dim(nii_labels))==3)

  # Get ROI masks.
  ROI_noise.default <- list(
    wm_cort = c(3000:4035, 5001, 5002, 251:255),
    wm_cblm =  c(7, 46),
    csf = c(4, 5, 14, 15, 24, 31, 43, 44, 63, 72, 250)
  )
  if (is.null(ROI_noise)) {
    ROI_noise <- ROI_noise.default[c("wm_cort", "csf")]
  } else if (is.character(ROI_noise)) {
    stopifnot(all(ROI_noise %in% names(ROI_noise.default)))
    ROI_noise <- ROI_noise.default[unique(ROI_noise)]
  } else if (is.list(ROI_noise)) {
    ROI_noise <- ROI_noise
    stopifnot(is.numeric(do.call(c, ROI_noise)))
  } else {
    stop("`ROI_noise` argument is not in a recognized form.")
  }
  lapply(
    ROI_noise,
    function(x){array(nii_labels %in% x, dim=dim(nii_labels))}
  )
}

#' Anatomical CompCor for HCP NIFTI data: noise PCs
#'
#' Computes the noise principal components (PCs) for aCompCor from HCP-format
#'  data. Obtains the noise ROIs from the NIFTI fMRI data and the NIFTI labels,
#'  and then the PCs of each ROI (see \code{\link{noise_PCs}}). This function
#'  only computes the noise PCs: it does not clean any data. To clean the
#'  surface-based CIFTI data with aCompCor using these noise PCs, see
#'  \code{\link{CompCor_HCP_apply}}. (To clean other data, see
#'  \code{\link{CompCor_clean}}.) For general data, see \code{\link{CompCor}}.
#'
#' The noise ROI data is extracted from the full NIFTI array (rather than from a
#'  copy of the array subsetted to \code{idx}), which avoids duplicating the
#'  whole 4D array in memory.
#'
#' @inheritParams get_NIFTI_ROI_masks
#' @param nii \eqn{I} by \eqn{J} by \eqn{K} by \eqn{T} NIFTI object or array
#'  (or file path to the NIFTI) which contains whole-brain data, including the
#'  noise ROIs. In the HCP, the corresponding file is e.g.
#'  "../Results/rfMRI_REST1_LR/rfMRI_REST1_LR.nii.gz"
#' @param noise_nPC The number of principal components to compute for each
#'  noise ROI. Alternatively, values between 0 and 1, in which case they will
#'  represent the minimum proportion of variance explained by the PCs used for
#'  each noise ROI. The smallest number of PCs will be used to achieve this
#'  proportion of variance explained.
#'
#'  Should be a list or numeric vector with the same length as
#'  \code{ROI_noise}. It will be matched to each ROI based on the name of each
#'  entry, or if the names are missing, the order of entries. A single value
#'  is used for every noise ROI. Default: \code{5} (compute the top 5 PCs for
#'  each noise ROI). If more PCs are requested than the rank of a noise ROI's
#'  data, only as many PCs as the rank are used, with a warning.
#' @param noise_erosion  The number of voxel layers to erode the noise ROIs by.
#'  Should be a list or numeric vector with the same length as
#'  \code{ROI_noise}. It will be matched to each ROI based on the name of each
#'  entry, or if the names are missing, the order of entries. A single value
#'  is used for every noise ROI. Default: \code{NULL}, which
#'  will use a value of 0 (do not erode the noise ROIs).
#' @param idx A numeric vector indicating the timepoints to use, or
#'  \code{NULL} (default) to use all timepoints. (Indexing begins with 1, so
#'  the first timepoint has index 1 and the last has the same index as the
#'  length of the scan.)
#' @param center,scale Center the columns of the noise ROI data by median, and
#'  scale the columns of the noise ROI data by MAD? Default: \code{TRUE} for
#'  both.
#' @param prelim_nuisance Nuisance signals to regress from the noise ROIs
#'  before computing the PCs (see \code{\link{CompCor}}). A \eqn{T} by
#'  \eqn{P} numeric matrix, where \eqn{T} is the number of timepoints in
#'  \code{idx}. Default: \code{NULL} (do not do any preliminary nuisance
#'  regression).
#' @param verbose Should occasional updates be printed? Default:
#'  \code{FALSE}.
#'
#' @return A \code{"CompCor_noise"} object: a list with entries \code{"PCs"}
#'  (the noise PC scores for each noise ROI), \code{"var"} (the variance of
#'  each PC, as a sum of squares: it is not divided by the number of
#'  timepoints), and \code{"ROI_noise"} (the noise ROI masks, after erosion). This
#'  is the same form as the \code{"noise"} entry of the result of
#'  \code{\link{CompCor}}.
#'
#' @section References:
#'  \itemize{
#'    \item{Behzadi, Y., Restom, K., Liau, J. & Liu, T. T. A component based
#'      noise correction method (CompCor) for BOLD and perfusion based fMRI.
#'      NeuroImage 37, 90-101 (2007).}
#'    \item{Muschelli, J. et al. Reduction of motion-related artifacts in
#'      resting state fMRI using aCompCor. NeuroImage 96, 22-35 (2014).}
#' }
#'
#' @export
#'
#' @seealso CompCor, CompCor_clean, CompCor_HCP_apply
CompCor_HCP_calc <- function(
  nii, nii_labels,
  ROI_noise=c("wm_cort", "csf"), noise_nPC=5, noise_erosion=NULL,
  idx=NULL, center = TRUE, scale = TRUE,
  prelim_nuisance = NULL, verbose=FALSE){

  # Get NIFTI data.
  if (is.character(nii)) {
    if (verbose) { cat("Reading data NIFTI.\n") }
    nii <- read_nifti(nii)
  }
  stopifnot(length(dim(nii))==4)
  T_nii <- dim(nii)[4]

  # Get NIFTI ROI masks.
  if (verbose) { cat("Reading labels NIFTI.\n") }
  ROI_noise <- get_NIFTI_ROI_masks(nii_labels, ROI_noise)
  stopifnot(all( dim(ROI_noise[[1]]) == dim(nii)[1:3] ))

  # Check `idx`.
  if (is.null(idx)) { idx <- seq(T_nii) }
  stopifnot(is.numeric(idx))
  stopifnot(all(idx %in% seq(T_nii)))
  if (length(idx) < 10) {
    warning("There are very few `idx`.\n")
  }

  # Check `prelim_nuisance`.
  if (!is.null(prelim_nuisance)) {
    prelim_nuisance <- as.matrix(prelim_nuisance)
    if (nrow(prelim_nuisance) != length(idx)) {
      stop("`prelim_nuisance` must have as many rows as the length of `idx`.")
    }
  }

  # Get the noise ROI data (with erosion) for all timepoints, then drop the
  #   timepoints not in `idx`.
  if (verbose) { cat("Extracting noise ROIs.\n") }
  fmt <- format_data(
    X=nii, ROI_data=NULL, ROI_noise=ROI_noise,
    noise_nPC=noise_nPC, noise_erosion=noise_erosion
  )
  rm(nii)
  X_noise <- lapply(fmt$X_noise, function(x){ x[idx, , drop=FALSE] })

  # Compute the noise components (with the preliminary nuisance regression).
  if (verbose) { cat("Computing noise components.\n") }
  out <- noise_PCs(
    X_noise=X_noise, center=center, scale=scale, noise_nPC=fmt$noise_nPC,
    prelim_nuisance=prelim_nuisance
  )
  new_CompCor_noise(out$PCs, out$var, fmt$ROI_noise)
}

#' Clean HCP CIFTI data with aCompCor
#'
#' Regresses noise PCs from HCP CIFTI data. The PCs can be calculated from the
#'  NIFTI fMRI data and NIFTI labels with \code{\link{CompCor_HCP_calc}}. This is
#'  a wrapper to \code{\link{CompCor_clean}} which handles the CIFTI data.
#'
#' @param cii \code{"xifti"} (or file path to the CIFTI) from which the noise
#'  ROI components will be regressed. In the HCP, the corresponding file is
#'  e.g.
#'  "../Results/rfMRI_REST1_LR/rfMRI_REST1_LR_Atlas_MSMAll.dtseries.nii".
#' @param noise The noise components, as returned by
#'  \code{\link{CompCor_HCP_calc}} (i.e. a list with an entry named
#'  \code{"PCs"}, a list of \eqn{T} by \eqn{Q_i} matrices).
#' @param idx A numeric vector indicating the timepoints of \code{cii} to use,
#'  or \code{NULL} (default) to use all timepoints. This should match the
#'  timepoints used to compute \code{noise}.
#' @param brainstructures Choose among "left", "right", and "subcortical".
#'  Only used if \code{cii} is a file path. Default: \code{c("left", "right")}
#'  (cortical data only)
#' @param DCT Add DCT bases to the nuisance regression? Use an integer to
#'  indicate the number of cosine bases. Use \code{0} (default) to forgo
#'  detrending.
#'
#'  An intercept is always included in the regression, so the data does not
#'  need to be centered.
#'
#'  Note that if the CIFTI data has as many locations as timepoints (e.g.
#'  parcellated data), it must be oriented with timepoints along the columns,
#'  as usual for a \code{"xifti"}; see \code{\link{CompCor_clean}}.
#' @param nuisance_too A matrix of nuisance signals to add to the nuisance
#'  regression. Should have \eqn{T} rows. \code{NULL} to not add additional
#'  nuisance regressors (default).
#' @param verbose Should occasional updates be printed? Default:
#'  \code{FALSE}.
#'
#' @return The cleaned surface-based data as a \code{"xifti"} object.
#'
#' @export
#'
#' @seealso CompCor_HCP_calc, CompCor_clean
CompCor_HCP_apply <- function(
  cii, noise, idx=NULL, brainstructures=c("left", "right"),
  DCT = 0, nuisance_too = NULL, verbose=FALSE){

  stopifnot(is.list(noise), !is.null(noise$PCs))
  if (!requireNamespace("ciftiTools", quietly = TRUE)) {
    stop("Package `ciftiTools` is required. Please install it.")
  }

  # Get CIFTI data.
  if (is.character(cii)) {
    cii <- ciftiTools::read_cifti(
      cii, brainstructures=brainstructures, verbose=verbose
    )
  }
  stopifnot(all(names(cii) == c("data", "surf", "meta")))

  # Drop idx.
  if (!is.null(idx)) { cii <- ciftiTools::select_xifti(cii, idx) }

  # Clean the data (V x T) with the noise PCs, then return in "xifti" format.
  ciftiTools::newdata_xifti(
    cii, CompCor_clean(as.matrix(cii), noise, DCT=DCT, nuisance=nuisance_too)
  )
}
