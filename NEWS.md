# 0.11.0

* `as.matrix_ifti()`: new argument `mask`, for NIFTI data and 4D arrays: the
  voxels to keep, as a 3D array, NIFTI object or NIFTI file. Without it, the
  voxels which are not always zero or missing are kept, as before.

# 0.10.1

Changes in results:

* `dct_bases()`: there are `T_ - 1` bases, so index `T_` is now an error (it was a column of zeros). `temporal_filter()` with `lpf` no longer includes that column, which had changed the lowpass-filtered result.
* `norm_BOLD()`: one pivoted QR for the nuisance regression, intercept and residual SD. The `nuisance` regressors are centered, so `mu` is the mean level of the BOLD signal.
* `plot_FC_gg()`: the x-axis labels were mirrored; `uppertri_means` averaged the wrong cells. The block means now exclude the diagonal.
* `match_nets()`: parcels are identified by their values rather than assumed to be `1:max`; returns the key of the matching parcel in `B`, and `NA` for no overlap. Much faster for two parcellations.
* `as.matrix_ifti()`: `TbyV` is honored for every format; an input which cannot be converted is an error.
* `expand_RPs()`: unique column names (`_d`, `_sq`, `_d_sq`).
* `noise_PCs()`: no more PCs than the rank of the noise ROI data; voxels with missing values are removed.
* `crop_vol()`: crops to the first and last non-empty slices, so that `pad_vol()` restores the original.
* `vox_locations()`: `coords` is always a matrix, including for a mask with no voxels (which no longer warns).

Other:

* `crop_vol()`, `pad_vol()` and `vox_locations()` are brought up to date with the copies which were in `ciftiTools` (and are removed from it): `crop_vol()` and `pad_vol()` accept 4D arrays, cropping or padding the three spatial dimensions; `vox_locations()` accepts a numeric 0/1 mask and a 3 x 4 `trans_mat`; clearer errors for invalid arguments. `uncrop_vol()`, the same function as `pad_vol()`, is now exported.
* `despike_3D()` accepts a matrix of time series, with one shared fit for the `"NEW"` method.
* `fsl_bptf()`: faster when both filters are used; accepts a vector or data.frame.
* Many fixes for edge cases (single voxels, timepoints, groups or rows; `NA` values; data.frame input) in the CompCor, volume, plotting and filtering functions.
* Documentation corrected to match the code.

# 0.10.0

* `fsl_bptf()` and `fmat_mult()`: `out_idx_by_var` now defaults to the orientation of the input data, so the output is no longer transposed by default when `dat_idx_by_var=FALSE`. To get the old behavior, set `out_idx_by_var=TRUE`.
* Fix the examples for `gaussian_hpf_mat()` and `gaussian_lpf_mat()`, which used the wrong argument names.
* Document the FSL and HCP conventions for choosing `HP_sigma` and `LP_sigma` in the function examples.

# 0.9.0

* Refactor aCompCor into noise-PC calculation and data-cleaning steps. 
* Add `prelim_nuisance` support before PC calculation.
* Replace `CompCor_HCP()` and `CompCor_HCP_cii()` with `CompCor_HCP_calc()` and `CompCor_HCP_apply()`. Rename `CompCor.noise_comps()` to `noise_PCs()` and standardize the noise-PC result format.
* Correct `fsl_bptf()` and use efficient matrix multiplication to apply the filter.
* Revamp `despike_3D()`.
* Preserve the intercept when scaling design matrices, and fix edge cases in
  `scale_timeseries()` and `all_binary()`.
* More efficient CompCor and nuisance regression code.

# 0.8.0

* `norm_BOLD` overhaul: big regression; update scaling.
* Replace `dice_overlap` with `dice_coef`. Draft `match_nets`.

# 0.7.0

* Remove `dim_reduce`
* Fixes and updates to `plot_FC_gg`
* Add `dice_overlap`
* Center BOLD data for `dual_reg_parc` 

# 0.6.0

* Update `UT2mat`. Default: symmatric matrix. 
* Add `plot_FC_gg` from `templateICAr`
* enable `lines="all"` in `plot_FC`.

# 0.5.0

* Add `expand_RPs`
* Add highpass filter to `fsl_bptf`


# 0.4.0

* Add `all_binary`.

# 0.3.2

* Add workaround for when PESEL estimates zero components.

# 0.3.1

* Add back `dim_reduce` for now, but warn of its deprecation (moved to `templateICAr`).
* Add draft of first step of `harmonize`

# 0.3.0

* Do not transpose matrix at the end of `scale_timeseries`.
* More robust PCA, to handle co-linear columns and try another routine if fail

# 0.2.0

* Export more functions