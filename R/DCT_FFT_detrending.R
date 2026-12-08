#' Generate cosine bases for the DCT
#'
#' https://en.wikipedia.org/wiki/Discrete_cosine_transform "DCT II"
#'
#' Basis \eqn{k} is \eqn{\cos(\pi k (t - 1/2) / T)} for \eqn{t = 1, \dots, T}.
#'  There are \eqn{T-1} bases, \eqn{k = 1, \dots, T-1}. They are orthogonal to
#'  each other and to the constant (the \eqn{k=0} term, which is not included
#'  here), and each has a sum of squares of \eqn{T/2}. Together with the
#'  constant they span all timeseries of length \eqn{T}, so there is no basis
#'  for \eqn{k = T}: the formula is zero at every timepoint.
#'
#' @param T_ Length of timeseries
#' @param n Number of cosine bases (indices \code{1:n}), at most \code{T_ - 1}.
#'  Ignored if \code{idx} is provided.
#' @param idx Optional integer vector of specific basis indices to compute
#'  (each in \code{1:(T_-1)}). Avoids building the full matrix of bases.
#'
#' @return Matrix with cosine bases along columns
#'
#' @export
dct_bases <- function(T_, n, idx=NULL){

  stopifnot(is_posNum(T_))
  if (is.null(idx)) {
    stopifnot(is_posNum(n))
    if (n > T_ - 1) {
      stop("There are only `T_ - 1` DCT bases (", T_ - 1, "), other than the constant.")
    }
    idx <- seq_len(floor(n))
  }
  stopifnot(is.numeric(idx), all(idx >= 1))
  if (any(idx > T_ - 1)) {
    stop("`idx` must be in `1:(T_-1)`: there are only `T_ - 1` DCT bases, other than the constant.")
  }

  tt <- (seq_len(T_) - 1/2) / T_
  cos(pi * outer(tt, idx))
}

#' DCT and frequency conversion
#'
#' Convert between number of DCT bases and Hz of highpass filter
#'
#' Provide either \code{n} or \code{f} to calculate the other.
#'
#' If only the total length of the scan is known, you can set that to \code{TR}
#' and use \code{T_=1}.
#'
#' \eqn{f = n / (2 * T_ * TR)}
#'
#' @param T_ Length of timeseries (number of timepoints)
#' @param TR TR of the fMRI scan, in seconds (the time between timepoints)
#' @param n Number of cosine bases
#' @param f Hz of highpass filter
#'
#' @return If \code{n} was provided, the highpass filter cutoff (Hz) is returned.
#'  Otherwise, if \code{f} was provided, the number of cosine bases is returned.
#'  The result should be rounded before passing to \code{\link{dct_bases}}
#'
#' @export
dct_convert <- function(T_, TR, n=NULL, f=NULL){

  stopifnot(is_posNum(T_))
  stopifnot(is_posNum(TR))
  stopifnot(xor(is.null(n), is.null(f)))

  if (is.null(n)) {
    return(f * 2 * T_ * TR)
  } else if (is.null(f)) {
    return(n / (2 * T_ * TR))
  } else { stop() }
}

#' @rdname dct_convert
#' @export
dct2Hz <- function(T_, TR, n){
  dct_convert(T_, TR, n=n)
}

#' @rdname dct_convert
#' @export
Hz2dct <- function(T_, TR, f){
  dct_convert(T_, TR, f=f)
}

#' FFT detrending
#'
#' @param X \eqn{T \times V} numeric matrix. Each column is a voxel or vertex
#'  time series.
#' @param N Number of low-frequency FFT entries to remove (the mean through
#'  \code{N-1} cycles per scan), along with their conjugate entries.
#'
#' @return Detrended \code{X}
#'
#' @importFrom stats mvfft
#'
#' @keywords internal
fft_detrend <- function(X, N) {

  stopifnot(is.numeric(X) && (length(dim(X))==2))
  stopifnot(is_posNum(N))

  T_ <- nrow(X)
  Y <- mvfft(X)
  # Zero the low frequencies and their conjugates, to keep the result real.
  Y[seq_len(N),] <- 0
  if (N > 1) { Y[seq(T_-N+2, T_),] <- 0 }
  Re(stats::mvfft(Y, inverse=TRUE)) / T_
}

#' Temporal filtering (bandpass, highpass, lowpass) with DCT or FFT
#'
#' @param X A numeric matrix, with each column being a timeseries to filter
#'  For fMRI data, \code{X} should be \code{T} timepoints by \code{V} brain
#'  locations.
#' 
#'  Alternatively, a single integer giving the number of timepoints in data.
#'  The return value will be the suitable set of DCT bases. Only works with
#'  \code{method == "DCT"}.
#' @param TR The time step between adjacent rows of \code{X}, in seconds.
#' @param hpf The frequency of the highpass filter, in Hertz. Default:
#'  \code{.008}. Must be less than the Nyquist frequency, \code{1/(2*TR)}.
#'  \code{NULL} skips highpass filtering.
#' @param lpf The frequency of the lowpass filter, in Hertz. Default: \code{NULL}
#'  (skip lowpass filtering). If both are provided, \code{lpf > hpf} must be true.
#' @param method \code{"DCT"} (default) or \code{"FFT"}. FFT is not compatible
#'  with \code{lpf} yet.
#'
#'  With \code{"DCT"}, an intercept and the DCT bases with frequencies up to
#'  the one nearest \code{hpf} (and from the one nearest \code{lpf}) are
#'  regressed from the data; basis \eqn{k} has frequency
#'  \eqn{k / (2 \times T \times TR)}. With \code{"FFT"}, the lowest
#'  \code{round(hpf * TR * T)} FFT frequencies (including the mean) are
#'  removed; these are spaced \eqn{1 / (T \times TR)} apart. So the two
#'  methods do not remove exactly the same frequencies for the same
#'  \code{hpf}.
#' @param verbose Print messages? Default: \code{FALSE}. (Not an argument
#'  of \code{detrend}, which also does not have \code{lpf}.)
#'
#' @return Filtered \code{X}, or if \code{X} was an integer, the set of DCT
#'  bases to use for nuisance regression (not including an intercept; a matrix
#'  with zero columns if there are none). The filtered data is always
#'  centered: the mean of each column is removed, even if no frequencies are
#'  (e.g. if both \code{hpf} and \code{lpf} are \code{NULL}).
#'
#' @export
#'
#' @examples
#' temporal_filter(matrix(rnorm(700), nrow=100), TR=.72)
temporal_filter <- function(
  X, TR,
  hpf=.008, lpf=NULL,
  method=c("DCT", "FFT"),
  verbose=FALSE) {

  # Argument checks.
  X_int <- is_posNum(X) && X == round(X)
  if (!X_int) {
    X <- as.matrix(X)
    stopifnot(is.numeric(X))
  }
  stopifnot(is_posNum(TR))
  stopifnot(is.null(hpf) || is_posNum(hpf))
  stopifnot(is.null(lpf) || is_posNum(lpf))
  if (!is.null(hpf)) { stopifnot(hpf < 1/TR/2) }
  if (!is.null(hpf) && !is.null(lpf)) { stopifnot(lpf > hpf) }
  if (is.null(hpf) && is.null(lpf)) {
    return(if (X_int) { matrix(0, nrow=X, ncol=0) } else { colCenter(X) })
  }
  method <- match.arg(method, c("DCT", "FFT"))

  # Get number of timepoints.
  T_ <- if (X_int) { X } else { nrow(X) }

  # DCT ------------------------------------------------------------------------
  if (method == "DCT") {
    # Get vector of frequencies associated with each DCT basis index.
    # The bases are indices 1 to T-1. Index 0 is the constant. Index T is the
    #   Nyquist frequency, at which the cosine is zero at every timepoint, so
    #   it is not a basis. Indices 0, T and T+1 are included here to detect
    #   cutoffs at which to skip filtering or raise an error.
    freq_exp <- dct_convert(T_, TR, n=seq(0, T_+1)) 

    # Initialize nuisance matrix.
    nmat <- NULL
    hpf_idx <- 0

    # Collect DCT HPF bases.
    if (!is.null(hpf)) {
      hpf_idx <- which.min(abs(freq_exp - hpf)) - 1 # 0: skip. T_+1: error
      if (hpf_idx == 0) {
        if (verbose) { cat("0 bases for HPF (after rounding).\n") }
      } else if (hpf_idx == T_+1) {
        stop("`hpf` is too high.")
      } else {
        # The intercept and all T-1 bases span everything.
        if (hpf_idx >= T_-1) { warning("No DOF left."); hpf_idx <- T_-1 }
        if (verbose) { cat(hpf_idx, "bases for HPF.\n") }
        nmat_hpf <- dct_bases(T_, idx=seq_len(hpf_idx))
        colnames(nmat_hpf) <- paste(round(freq_exp[1+seq_len(hpf_idx)], 4), "Hz")
        nmat <- cbind(nmat, nmat_hpf)
      }
    }

    # Collect the DCT LPF bases.
    if (!is.null(lpf)) {
      lpf_idx <- which.min(abs(freq_exp - lpf)) - 1 # 0: error. T_ or T_+1: skip
      # Check redundancy with hpf.
      if (!is.null(hpf)) {
        if (hpf_idx > 0 && lpf_idx == hpf_idx) {
          lpf_idx <- lpf_idx + 1 # avoid regressing same idx twice.
        }
        if (lpf_idx == hpf_idx + 1) {
          warning("No DOF after LPF and HPF.")
        }
      }
      if (lpf_idx == 0) {
        stop("`lpf` is too low.")
      } else if (lpf_idx >= T_) {
        if (verbose) { cat("0 bases for LPF (after rounding).\n") }
      } else {
        if (verbose) { cat(T_ - lpf_idx, "bases for LPF.\n") }
        if (lpf_idx == 1) { warning("No DOF left.") }
        lpf_seq <- seq(lpf_idx, T_-1)
        nmat_lpf <- dct_bases(T_, idx=lpf_seq)
        colnames(nmat_lpf) <- paste(round(freq_exp[1+lpf_seq], 4), "Hz")
        nmat <- cbind(nmat, nmat_lpf)
      }
    }

    if (X_int) {
      # (A matrix with zero columns, rather than `NULL`, if there are no bases.)
      return(if (is.null(nmat)) { matrix(0, nrow=T_, ncol=0) } else { nmat })
    }

    # Do nuisance regression with an intercept and the collected DCT bases.
    nmat <- cbind(rep(1, T_), nmat)
    out <- nuisance_regression(X, nmat)

  # FFT ------------------------------------------------------------------------
  } else if (method == "FFT") {
    if (X_int) { stop("Not applicable: integer X value for FFT (number of timepoints). Please provide data.") }
    if (!is.null(lpf)) { stop("Not implemented: lowpass-filtering with FFT.") }

    # [NOTE] This code used to be used for DCT too, before lpf was implemented.
    N <- switch(method,
      #DCT = round(hpf * TR * T_ * 2),
      FFT = round(hpf * TR * T_)
    )
    if (N < 1) { return(colCenter(X)) }
    if (N > T_/2) { #ifelse(method=="DCT", T_, T_/2)) {
      stop("Maximum `hpf` for this data is: ", round(1/(TR*2), digits=5), " Hz.")
    }
    out <- switch(method,
      #DCT = nuisance_regression(X, cbind(1, dct_bases(T_, N))),
      FFT = fft_detrend(X, N)
    )
  }

  out
}

#' @rdname temporal_filter
#' @export
detrend <- function(X, TR, hpf=.008, method=c("DCT", "FFT")) {
  temporal_filter(X=X, TR=TR, hpf=hpf, lpf=NULL, method=method)
}