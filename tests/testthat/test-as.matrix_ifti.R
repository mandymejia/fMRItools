# A T x V matrix placed at random voxels of a 6 x 5 x 4 volume, in order of
#   voxel index. Some columns are always zero; the other voxels are zero too.
mask_test_data <- function(){
  set.seed(2)
  nT <- 12; mask <- array(FALSE, c(6, 5, 4))
  mask[sort(sample(length(mask), 50))] <- TRUE
  X <- matrix(rnorm(nT*50), nT); X[, c(3, 20)] <- 0
  arr <- array(0, c(dim(mask), nT))
  arr[rep(mask, nT)] <- t(X)
  list(X=X, arr=arr, mask=mask)
}

test_that("as.matrix_ifti masks 4D data with `mask`", {
  d <- mask_test_data(); X <- d$X; arr <- d$arr; mask <- d$mask
  # Without a mask: the voxels which are not always zero.
  expect_identical(as.matrix_ifti(arr), X[, -c(3, 20)])
  # With a mask: exactly those voxels, including always-zero ones.
  expect_identical(as.matrix_ifti(arr, mask=mask), X)
  expect_identical(as.matrix_ifti(arr, mask=mask, TbyV=FALSE), t(X))
  z <- as.matrix_ifti(arr, mask=mask, meta=TRUE)
  expect_identical(z$data, X); expect_identical(z$meta$mask, mask)
  # Numeric masks, and masks with trailing dimensions of length one.
  expect_identical(as.matrix_ifti(arr, mask=mask*2), X)
  expect_identical(as.matrix_ifti(arr, mask=array(mask*1, c(dim(mask), 1))), X)
  # A smaller mask.
  mask2 <- mask; mask2[,, 3:4] <- FALSE
  expect_identical(as.matrix_ifti(arr, mask=mask2), X[, mask2[mask]])
})

test_that("as.matrix_ifti `mask` works with NIFTI objects and files", {
  skip_if_not_installed("RNifti")
  d <- mask_test_data(); X <- d$X; arr <- d$arr; mask <- d$mask
  expect_identical(as.matrix_ifti(RNifti::asNifti(arr), mask=RNifti::asNifti(mask*1)), X)
  f <- tempfile(fileext=".nii.gz"); f_mask <- tempfile(fileext=".nii.gz")
  on.exit(unlink(c(f, f_mask)))
  RNifti::writeNifti(arr, f, datatype="double")
  RNifti::writeNifti(mask*1, f_mask, datatype="uint8")
  expect_identical(as.matrix_ifti(f, mask=f_mask), X)
  expect_identical(as.matrix_ifti(f, mask=mask), X)
  skip_if_not_installed("oro.nifti")
  expect_identical(as.matrix_ifti(oro.nifti::nifti(arr), mask=oro.nifti::nifti(mask*1)), X)
})

test_that("as.matrix_ifti checks `mask`", {
  d <- mask_test_data(); X <- d$X; arr <- d$arr; mask <- d$mask
  expect_error(as.matrix_ifti(X, mask=mask), "only be used with NIFTI")
  expect_error(as.matrix_ifti(arr, mask=mask[,, 1:3]), "6 x 5 x 4. `mask` has dimensions 6 x 5 x 3")
  expect_error(as.matrix_ifti(arr, mask=as.vector(mask)), "`mask` has no dimensions")
  expect_error(as.matrix_ifti(arr, mask=mask & FALSE), "`mask` is empty")
  mask_na <- mask*1; mask_na[1] <- NA
  expect_error(as.matrix_ifti(arr, mask=mask_na), "`mask` has missing values")
  expect_error(as.matrix_ifti(arr, mask="mask.txt"), "should be a NIFTI file")
  expect_error(as.matrix_ifti(arr, mask=array("a", dim(mask))), "should be a 3D array")
})
