# Round 1.2 and 1.3 readiness

December 9, 2026. This is a metadata preflight and launch plan, not approval
to apply a new correction or run an imperfect-correction retrieval. The
uncorrected and exact-correction (1.1) batch remains unchanged.

## High-resolution lookup inputs

The source is the [O2 A-band Stokes LUT](/home/sanghavi/data/RamanSIFgrid/O2ABand/),
not an OCO-convolved correction. It supplies Rayleigh, Cabannes and RRS
Stokes I, Q and U on a wavenumber grid. The required nadir parent is
`o2a_raman_lut_psurf1000.nc`. Its SHA256 matches the file used in Round 7:

```
502a3070ff6db5041285222172a2584e89c7845dca8841adf21538097b1fe1b2
```

Verified for all 80 Round 1 scenes:

| Coordinate | Requirement and coverage |
| --- | --- |
| Solar zenith | 30 degrees. Existing interpolation coordinate is cos(SZA), with degree knots 26.002838 and 31.988062 and weights 0.35300449 and 0.64699551. All needed Stokes values at both knots passed finite and missing-value checks. |
| View/azimuth | VZA = RAz = 0, exact on the nadir parent. No interpolation along either dimension for this campaign. An off-nadir use would require validation of the separate viewing tables and periodic azimuth treatment. |
| Pressure/elevation | The LUT's elevation-dependent coordinate is surface pressure, not an independent height coordinate. Nodes are 500, 750 and 1000 hPa. All truth pressures are exactly 1000 hPa, so use that slice with no pressure interpolation or use of fitted pressure in either arm. |
| Surface | Scalar Lambertian albedo nodes from 0 to 1. Reconstruct the true O2 A-band Legendre reflectance spectrum for 1.2 on the original wavenumber basis. The four truth spectra span roughly 0.2701 to 0.4707 in aggregate and are in bounds. For 1.3 use the corresponding successful uncorrected member's fitted coefficients, not a scene-average or a different member's fit. |
| Spectrum | LUT: 7,747 high-resolution nodes, 12738.8535--13513.4541 [cm^-1]. The common truth grid has 2,735 nodes, 12936.6104--13210.0107 [cm^-1]; none are exact LUT nodes. The 934 O2 detector centers are 758--771.995 nm, with full six-sigma support from 757.8981 to 772.0969 nm for the archived Gaussian. Both high-resolution grids cover that support. |
| Aerosol and SIF | Aerosol extinction and SIF source are exactly zero in the nadir LUT. The retrieval itself still fits the original 37 parameters, including aerosol and signed SIF, for both zero and nonzero truth cases. |

The LUT uses a reduced 12-layer AFGL atmosphere and historical numerical
settings; the synthetic truth uses the 19-layer ACOS grid. Querying a
scalar-albedo LUT with wavelength-dependent reflectance is also approximate
because Raman scattering couples wavelengths. Profile differences,
unrepresented SIF, and that approximation can contribute to the 1.2
residual as well as aerosols. Do not interpret 1.2 versus 1.1 as an isolated
aerosol experiment.

## Observation builder and validation gate

1. Bracket geometry and surface pressure on their respective axes, using
   exact nodes when available. Interpolate the three Stokes components
   consistently at the requested reflectance values; use the full
   campaign O2 A-band spectral basis for the Legendre polynomial, not the
   LUT limits. Reject out-of-domain queries; no clipping or extrapolation.
2. Form high-resolution `DeltaS = S_Cab + S_RRS - S_Rayl`. Since the
   truth and LUT grids are offset, explicit linear wavenumber
   interpolation is needed for comparisons on the common truth grid.
   For the production instrument path, the candidate baseline is to
   retain native LUT nodes and convolve there before detector resampling,
   as in Round 7. Compare it with interpolation to the current high-res
   truth grid before convolution on a common detector grid, since the
   extra interpolation can smooth narrow features. Record both numerical
   effects before selecting the production spectral route.
3. Apply the unchanged Round 1 synthetic detector operator to each
   correction: `M11*I - M12*Q + M13*U`, convert per-wavenumber density
   to per-nm with `1e7/lambda_nm^2`, convolve with the 0.04 nm FWHM
   wavelength-space Gaussian truncated at six sigma, and sample the
   stored O2 detector centers. Use the archived analyzer coefficients
   and the existing Julia implementation as the independent check. Do
   not introduce M11 normalization or change spectral units.
4. Subtract this correction from the **original uncorrected observation**,
   only in the O2 band. Freeze one correction per scene for 1.2; for 1.3
   evaluate one per member from its own verified uncorrected fit. Never
   subtract the correction twice or use a 1.2 result as input to 1.3.
   The two CO2 bands, saved noise vectors and seeds, and diagonal
   detector covariance must be identical to Round 1. Uncertainty from
   fitted reflectance in 1.3 is not propagated into that covariance.
5. Write an isolated immutable correction release with the high-res
   Stokes inputs, interpolated reflectance, detector correction, and
   input hashes. Check the sign, ILS support, equality of 1.2 and 1.3
   when given identical coefficients, and exact CO2/noise/covariance
   preservation. Report the residual from exact 1.1 in the existing
   detector-noise units by aerosol and SIF regime. These are gates still
   to be implemented/run, not results of this preflight.

Potential reuse: `build_round7_observations.py` has independent pressure
and solar brackets, reflectance interpolation and a synthetic-operator
port. Reuse those utilities and the instrument regression, not the
Round 5 state layout, priors, or its ten-member mean reflectance.

## Wurst cutover

- Do not replace the source, inputs, or outputs of the running four-GPU
  uncorrected/1.1 batch. Finish and verify each Wurst shard before reusing
  its GPU. Curry can continue its original shards.
- 1.2 needs the truth reflectance and prepared observations, not
  completed uncorrected fits, so it need not wait for Curry to finish.
  Reuse uncorrected results as they arrive for matched comparisons.
  After the observation gate and noiseless clear/aerosol fit checks,
  split the 880 new 1.2 fits into nonoverlapping Wurst scene lists and
  use the existing isolated Wurst CUDA runtime configuration.
- Keep Round 1.2 and 1.3 in new arm directories with their own observation
  hashes and run manifests. Keep the original signed solver/adapter
  unchanged; the new entry point should reuse its forward/Jacobian and
  fit checks. Do not rerun the uncorrected or 1.1 controls.
- 1.3 depends on individual successful uncorrected fit files. Do not
  substitute another member when a fit is missing, nonconverged, or
  rejected. Keep that limitation visible in the attempt ledger.

Before committing the new run, settle the candidate spectral route and
the interpretation of the historical LUT differences, then verify an
actual correction release and a launch command. No 1.2 or 1.3 observations,
fits, or automatic launches were created by this preflight.
