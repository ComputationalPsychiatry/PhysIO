# tSNR and mean-signal sensitivity assessment

`tapas_physio_compute_tsnr_spm` accepts an optional sixth argument, `method`.
`tapas_physio_compute_tsnr_gains` accepts the same option as its fifth argument.
Omitting it preserves the historical calculation and filenames.

| Method | Signal / noise definition | Interpretation |
|---|---|---|
| `kasper_2017_style` (legacy default) | Mean / temporal SD of SPM's contrast-adjusted, filtered and whitened time series | Historical PhysIO assessment; a retained transformed intercept may contribute to the measured SD. |
| `zhai_afni_style` | Pre-GLM temporal mean / sample SD of unwhitened GLM residuals | Remaining fluctuations in original signal units; no model-specific residual degrees-of-freedom correction. |
| `corbin_spm_style` | Mean-signal contrast estimate / its GLM standard error | Sensitivity/precision of the mean estimate, rather than conventional tSNR. |

## Definitions and limitations

For Kasper, the adjusted series contains contributions retained by the selected
contrast. A constant transformed by filtering/whitening, `K*W*ones`, need not
remain constant over time. Ordinary temporal SD cannot distinguish this fitted
baseline variation from noise. Legacy negative gains therefore need not imply
that the fitted model's residual sum of squares increased. The legacy `iC=NaN`
case removes even the mean: it computes mean(residual)/SD(residual), which is
not the reciprocal residual standard deviation.

For both new methods, the selected nuisance columns are fitted together with
SPM's session constants. The signal baseline is excluded from the residuals.
SPM's `spm_filter`, `spm_sp`, `spm_SpUtil` and image IO routines are reused.
Each subset is fitted using the input model's **fixed** filter, whitening and
estimated covariance; no new ReML covariance estimation is performed. Thus
within-model comparisons are conditional on that common covariance estimate.

Zhai uses the pre-GLM mean independently of the residual calculation. Here the
filtered/whitened residual is mapped back with `W \ residual`, retaining removal
of SPM's implicit drift subspace. Its sample SD uses the usual `N-1` denominator,
not a model-specific residual-DoF denominator. The method adopts Zhai's stated
metric with SPM estimates. It **does not reproduce AFNI's voxelwise ARMA(1,1)
estimation**. Unwhitened residuals are an explicit implementation choice,
analogous to AFNI `-Rerrts`; the paper does not specify whether its denominator
used `-Rerrts` or `-Rwherr`. No AFNI installation is required.

Corbin computes `c0'*beta / sqrt(ResMS * c0'*Bcov*c0)`, using the same formulas
as `spm_spm`/`spm_contrasts`. `ResMS = RSS / trace(R*V)` and
`Bcov = pinv(K*W*X)*V*pinv(K*W*X)'`, where `V` is `SPM.xX.V`, the covariance
**after** filtering/whitening. These quantities are recomputed for each reduced
design, not borrowed from the full fit. For multiple sessions, `c0` weights
session intercepts by their scan counts. This is an explicit extension of the
single-mean definition. Session constants must be identified in `SPM.xX.iB`;
the mean contrast must be estimable. Its meaning depends on how nuisance
regressors are centered. No additional centering is silently introduced.

Corbin accounts for **estimation uncertainty**, not a generic model-complexity
penalty such as AIC, BIC or Bayesian evidence. More fitted parameters can reduce
residual DoF, and covariance/collinearity can reduce precision. Its score can
therefore decrease despite a lower residual sum of squares. Under independent
noise with only an intercept it equals conventional tSNR times `sqrt(N)`.

Neither new metric is guaranteed to increase for nested models. GLS minimizes
weighted residual SS, not unwhitened temporal SD. Only a common-mean,
common-normalization RMS ratio of proper residuals **in the same fitting space**
has that monotonicity guarantee. Compare identical scans and masks, report
model dimension/remaining DoF separately, and assess preservation of signals of
interest rather than selecting a pipeline solely by a larger tSNR.

## Selecting models and computing gains

With `doInvert=true`, an F-contrast must select whole nuisance columns. General
weighted-difference contrasts cannot unambiguously identify a nuisance model
and are rejected. With `doInvert=false`, the contrast's null-model columns are
fitted, supporting PhysIO's existing `All but:` contrasts. Constants are always
included, regardless of the selected nuisance set.

For the new methods, `iC=0` selects a baseline-only model under the same temporal
filter; `iC=NaN` selects the complete design. Task columns enter only if selected
(or when using `NaN`). The same selection semantics apply to the reference.
Using a motion-only reference requires an F-contrast selecting the motion
columns, not an independently estimated motion-only SPM model.

```matlab
% iMotion and iMotionPhys are whole-column F-contrast indices in this SPM.
[tsnr, fileTsnr, ratio, fileRatio] = tapas_physio_compute_tsnr_spm( ...
    'SPM.mat', iMotionPhys, iMotion, true, false, 'zhai_afni_style');
gainPercent = 100 * (ratio - 1);

% Identical nuisance subsets, now compare mean-signal sensitivity.
[tMean, fileTMean, sensitivityRatio] = tapas_physio_compute_tsnr_spm( ...
    'SPM.mat', iMotionPhys, iMotion, true, false, 'corbin_spm_style');

% Complete design; no reference map requested.
tMean = tapas_physio_compute_tsnr_spm( ...
    'SPM.mat', NaN, [], false, false, 'corbin_spm_style');

% Existing four/five-argument calls retain Kasper's calculation.
legacy = tapas_physio_compute_tsnr_spm( ...
    'SPM.mat', iMotionPhys, iMotion, true, false, 'kasper_2017_style');
```

The new methods write `tSNR_<method>_con....nii` and
`tSNRRatio_<method>_con...vs....nii` into the SPM output folder. Corbin files
contain **t-scores**, despite the shared tSNR filename prefix/API. No new
contrasts, beta maps, or temporary residual images are created; `SPM.mat` is
unchanged. Maps and references are recomputed on every call, avoiding stale
reference maps. Voxels outside the GLM mask, nonfinite metrics and ratios with
nonpositive reference metrics are NaN. The implementation supports volumetric
SPM fMRI models; Zhai's unwhitening requires nonsingular `W`.

## References

- Kasper et al. (2017), *The PhysIO Toolbox for Modeling Physiological Noise in
  fMRI Data*: https://doi.org/10.1016/j.jneumeth.2016.10.019
- Corbin et al. (2018), *Accurate modeling of temporal correlations in rapidly
  sampled fMRI time series*, Eqs. 4-7: https://doi.org/10.1002/hbm.24218
- Zhai et al. (2026), *Benchmarking fMRI Denoising Pipelines*, Sec. 2.3.4.1:
  https://doi.org/10.1002/hbm.70561
- AFNI residual outputs: https://afni.nimh.nih.gov/pub/dist/doc/program_help/3dREMLfit.html
