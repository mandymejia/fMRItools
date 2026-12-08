#' Find best matches for each network based on Dice overlap
#'
#' For each network (map or parcel) in A, it finds the network in B with which
#'  it has the highest Dice coefficient. (Some networks in B will have zero
#'  matches, and some will have more than one.)
#'
#' If the resolutions of A and B differ, it will try to resample B to match
#'  the resolution of A.
#'
#' @param A The networks to find matches for. Can be a CIFTI file path, a
#'  \code{"xifti"} object, a numeric matrix (locations by networks, and can be
#'  continuous or binary), or a locations-length vector giving the network index
#'  each location belongs to. 
#' @param B The networks to match to. Can be a CIFTI file path, a
#'  \code{"xifti"} object, a numeric matrix (locations by networks, and can be
#'  continuous or binary), a locations-length vector giving the network index
#'  each location belongs to, or the name of a parcellation included in 
#'  \code{ciftiTools} (\code{"Yeo_7"}, \code{"Yeo_17"},
#'  \code{"Schaefer_100"}, \code{"Schaefer_400"}, or \code{"Schaefer_1000"}).
#'  Default: \code{"Yeo_7"}. Note that the networks of a parcellation are its
#'  parcels (the unique values), so the \code{"Yeo_7"} parcellation in
#'  \code{ciftiTools} has more than seven: its networks are split into
#'  spatially separate parcels.
#' @param B_zero_drop If B is a parcellation (i.e. a vector of network indices),
#'  and the lowest parcel index is 0, drop that level? Sometimes the zero-valued
#'  parcel is used for the medial wall or other invalid locations. Default: 
#'  \code{TRUE}. If \code{FALSE}, treat it as a candidate for matching just like
#'  all the other parcels. (This applies only to \code{B}: a zero-valued
#'  parcel in \code{A} is always kept.)
#' @param brainstructures The brainstructures to use, if \code{A} and/or
#'  \code{B} are CIFTI data. Default: \code{"existing"} to use the
#'  brainstructures present in \code{A} (or in \code{B} if \code{A} is a matrix).
#' 
#' @return A numeric vector with one entry for each network in \code{A}, giving
#'  the network in \code{B} that is its best match: the column index, if
#'  \code{B} is a matrix, or the value (key) of the parcel, if \code{B} is a
#'  parcellation. The entry is \code{NA} for a network in \code{A} that does
#'  not overlap with any network in \code{B}. If \code{A} is a parcellation,
#'  its networks are its unique values in increasing order (\code{NA}
#'  locations do not belong to any network, but a zero-valued parcel is a
#'  network like any other).
#'
#'  \code{order(match_nets(A, B))} would give an
#'  indexing of \code{A} that rearranges its networks according to the order of
#'  networks in \code{B}.
#'
#' @export
#'
match_nets <- function(A, B="Yeo_7", B_zero_drop=TRUE, brainstructures="existing") {

  # A vector or matrix: make it a matrix now, so that `nrow` works below.
  if (is.numeric(A) || is.logical(A)) { A <- as.matrix(A) }
  if (is.numeric(B) || is.logical(B)) { B <- as.matrix(B) }

  # If either A or B are not logical/numeric vectors/matrices
  if ((is.list(A) || is.character(A)) || (is.list(B) || is.character(B))) {
    if (!requireNamespace("ciftiTools", quietly = TRUE)) {
      stop("Package \"ciftiTools\" needed to work with CIFTI data. Please install it", call. = FALSE)
    }

    # Check brainstructures match, if `A` and `B` are CIFTI.
    bs_all <- c("cortex_left", "cortex_right", "subcort")
    if (is_1(A, "character")) {
      A <- ciftiTools::read_cifti(A, brainstructures=brainstructures)
    }
    if (ciftiTools::is.xifti(A, message=FALSE)) {
      bs_here <- bs_all[vapply(bs_all, function(q){!is.null(A$data[[q]])}, FALSE)]
    } else {
      bs_here <- "existing" # determine based on B
    }

    # Load/read B
    if (is_1(B, "character")) {
      if (B %in% c("Schaefer_100", "Schaefer_400", "Schaefer_1000", "Yeo_7", "Yeo_17")) {
        B <- ciftiTools::load_parc(B)
      } else {
        B <- ciftiTools::read_cifti(B, brainstructures = bs_here)
      }
    }

    # Try to handle mismatch of number of rows. 
    # Several reasons: brainstructures, medial wall, resolution.
    if (nrow(A) != nrow(B)) {
      # Set medial wall values to zero. Handles discrepancies in medial wall shape/size.
      # [NOTE] Assumes that if `A` is a matrix, it includes the medial wall.
      if (ciftiTools::is.xifti(A, message=FALSE)) { A <- ciftiTools::move_from_mwall(A, 0) }
      if (ciftiTools::is.xifti(B, message=FALSE)) { B <- ciftiTools::move_from_mwall(B, 0) }

      # `bs_here`: what's in A, or B, if A is not a xifti.
      # `brainstructures`: what's requested, confirmed in A if xifti, and wanted in B.
      if (ciftiTools::is.xifti(B, message=FALSE)) {
        if (identical(bs_here, "existing")) {
          bs_here <- bs_all[vapply(bs_all, function(q){!is.null(B$data[[q]])}, FALSE)]
        }
        if (is_1(brainstructures, "character") && brainstructures=="existing") {
          message("Assuming `A` has these brainstructures: ", paste(bs_here, collapse=", "), ".")
          brainstructures <- bs_here
        }
        bs_missing <- setdiff(brainstructures, bs_here)
        if (length(bs_missing) > 0) {
          stop("These brainstructures are missing from `B`: ",
               paste(bs_missing, collapse=", "), "."
          )
        }

        # Remove bs in B not in A/brainstructures. If any bs in A/brainstructures not in B, raise error.
        bs_B <- bs_all[vapply(bs_all, function(q){!is.null(B$data[[q]])}, FALSE)]
        if (!setequal(bs_B, brainstructures)) {
          B <- ciftiTools::remove_xifti(B, remove=setdiff(bs_B, brainstructures))
          bs_B <- bs_all[vapply(bs_all, function(q){!is.null(B$data[[q]])}, FALSE)]
          bs_missing <- setdiff(brainstructures, bs_B)
          if (length(bs_missing) > 0) {
            stop("These brainstructures in `A` are missing from `B`: ",
                 paste(bs_missing, collapse=", "), "."
            )
          }
        }

        # Resample if necessary and possible.
        if (nrow(A) != nrow(B) && ("cortex_left" %in% brainstructures || "cortex_right" %in% brainstructures)) {
          message("`A` and `B` have different numbers of locations (rows). Will try to resample the cortex.")
          A_cortex_res <- max(nrow(A$data$cortex_left), nrow(A$data$cortex_right), na.rm=TRUE)
          B_cortex_res <- max(nrow(B$data$cortex_left), nrow(B$data$cortex_right), na.rm=TRUE)
          message("`A` total number of rows: ", nrow(A))
          message("`B` total number of rows: ", nrow(B))
          message("`A` cortex vertices: ", A_cortex_res)
          message("`B` cortex vertices: ", B_cortex_res)
          B <- ciftiTools::resample_xifti(B, resamp_res=A_cortex_res)
          message("new `B` number of rows: ", nrow(B))
        }
      }
    }
  }

  A <- as.matrix(A)
  B <- as.matrix(B)

  # Handle `NA` values in matrix case.
  if (ncol(A) > 1 && any(is.na(A))) {
    na_sums <- rowSums(is.na(A))
    if (!all(na_sums %in% c(0, ncol(A)))) {
      stop("Not allowed: locations `NA` for only some columns of `A`.")
    }
    A[na_sums == ncol(A),] <- 0
  }
  if (ncol(B) > 1 && any(is.na(B))) {
    na_sums <- rowSums(is.na(B))
    if (!all(na_sums %in% c(0, ncol(B)))) {
      stop("Not allowed: locations `NA` for only some columns of `B`.")
    }
    B[na_sums == ncol(B),] <- 0
  }

  if (nrow(A) != nrow(B)) { stop("`A` has ", nrow(A), " rows but `B` has ", nrow(B), " rows.") }

  # A single column of integers is a parcellation: each unique value is a
  #   network. (`NA` locations belong to no network.) Otherwise, each column is
  #   a network.
  is_parc <- function(x) { ncol(x) == 1 && all(c(x) == round(c(x)), na.rm=TRUE) }

  ## A. Its networks are its unique values, in increasing order.
  A_keys <- NULL
  if (is_parc(A)) {
    A <- c(A)
    A_keys <- sort(unique(A))
    if (length(A_keys) == 0) { stop("`A` is all `NA`.") }
    if (!identical(as.numeric(A_keys), as.numeric(seq_along(A_keys)))) {
      message(
        "The networks of `A` are its unique values in increasing order: ",
        paste(A_keys, collapse=", "), "."
      )
    }
  }

  ## B. Like A, but the zero level can be dropped, and the matches are
  ##  reported using the values (keys) of `B`.
  B_keys <- NULL
  if (is_parc(B)) {
    B <- c(B)
    B_keys <- sort(unique(B))
    if (B_zero_drop && length(B_keys) > 0 && B_keys[1] == 0) { B_keys <- B_keys[-1] }
    if (length(B_keys) == 0) { stop("`B` does not have any networks.") }
  }

  # Dice coefficient between each network in A (rows) and in B (columns).
  if (!is.null(A_keys) && !is.null(B_keys)) {
    # Two parcellations: count the overlaps with a contingency table, instead
    #   of with dense locations-by-networks indicator matrices.
    A <- factor(A, levels=A_keys); B <- factor(B, levels=B_keys)
    overlap <- unclass(table(A, B))
    dice_mat <- 2 * overlap / outer(c(table(A)), c(table(B)), "+")
  } else {
    # Indicator (one-hot) matrix for a parcellation.
    one_hot <- function(x, keys) {
      x <- outer(x, keys, "==")
      x[is.na(x)] <- FALSE
      x
    }
    if (!is.null(A_keys)) { A <- one_hot(A, A_keys) }
    if (!is.null(B_keys)) { B <- one_hot(B, B_keys) }
    dice_mat <- dice_coef(A, B)
  }

  # The best match for each network in A, or `NA` if it does not overlap with
  #   any network in B.
  best_match <- rep(NA_integer_, nrow(dice_mat))
  #   (For continuous maps the Dice coefficients can be negative, so "no
  #   overlap" is all coefficients being exactly zero.)
  has_match <- rowSums(dice_mat != 0, na.rm=TRUE) > 0
  best_match[has_match] <- apply(dice_mat[has_match,,drop=FALSE], 1, which.max)
  if (!is.null(B_keys)) { best_match <- B_keys[best_match] }
  as.numeric(best_match)
}
