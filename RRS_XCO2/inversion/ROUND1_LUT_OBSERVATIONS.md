# Round 1.2 and 1.3 LUT-corrected retrievals

See the [high-resolution LUT preflight](ROUND1_IMPERFECT_CORRECTION_READINESS.md)
for the input geometry, coverage and known approximations. This workflow
does not change the signed uncorrected or Round 1.1 solver or data.

## What the two arms do

- Round 1.2 uses the true O2 A-band spectral albedo, with one correction
  frozen for all eleven members of each scene.
- Round 1.3 uses the named A-band albedo coefficients from the same member's
  verified, converged, quality-passing uncorrected fit. It does not average
  fits, use a corrected fit, substitute a member, or use fitted pressure.
- Both use the same aerosol-free, SIF-off 12-layer AFGL LUT at the current
  truth geometry. They use exact nadir, azimuth and 1000-hPa nodes;
  interpolate in cosine of SZA and spectral Lambertian albedo on native
  LUT wavenumbers. Reflectance uses the original A-band Legendre anchor.
  No extrapolation or clipping is used, including between saved nodes.
- Form `DeltaS = S_Cab + S_RRS - S_Rayl` for Stokes I, Q and U, apply the
  existing signed OCO analyzer, per-nm conversion, six-sigma Gaussian with
  0.04 nm FWHM, and detector resampling. Subtract that net correction
  exactly once from the original uncorrected O2 measurements. Both CO2
  bands, the noise draws and seeds, and diagonal detector variances are
  preserved. There is no new noise or uncertainty propagation.
- The model is still the original elastic 19-layer model, with the same
  full state, priors, bounds, convergence settings, and forward/Jacobian
  parity gate. Aerosol and signed SIF are still retrieved. The source
  atmosphere and numerical differences in the LUT are part of the
  imperfect-correction experiment, not an isolated aerosol or layer test.

## CPU build and audit

From the study worktree, use a new output directory for each release:

```bash
root="$HOME/data/XCO2_RRS_sensitivity/new"
lut="$HOME/data/RamanSIFgrid/O2ABand"
p=RRS_XCO2/inversion
release="$root/observations_round1p2_v1"
python3 "$p/build_acos_round1_lut_observations.py" --root "$root" --lut-dir "$lut" --arm round1p2 --out "$release"
julia --startup-file=no --project="$root/env" "$p/ACOSRound1LUTRelease.jl" "$release"
julia --startup-file=no --project="$root/env" "$p/run_acos_round1_lut_retrievals.jl" plan "$release" 1 18
```

The builder checks the archived scene plan, priors, truth and original
observations and pins the LUT SHA256. The Julia audit independently
reconstructs the high-resolution interpolation and detector correction.
It checks exact matching noise, covariance, wavelength and original
measurement-minus-correction, including zero correction in both CO2
bands. It rejects a changed payload or albedo source. The per-scene
manifest lists every member and the origin of its reflectance.

Build 1.3 the same way with `--arm round1p3` and a different release
directory. The manifest distinguishes unpublished, nonconverged,
quality-rejected, solver-error, and out-of-domain inputs rather than
fabricating observations. A new version may include members whose
uncorrected fits have since been published. Completed outputs are
reused only when their per-member corrected radiance and provenance
still match. Old releases and attempted fits are never overwritten.

## Wurst after its current batch

Do not run the following until the relevant Wurst devices are free.
The launcher uses the existing Wurst-specific isolated CUDA cache;
set `ROUND1_WURST_DEPOT` if that tested cache has been rebuilt.

1. Run `bash RRS_XCO2/inversion/run_acos_round1_lut_wurst.sh pilot "$release" 0`.
   This runs just the clear and aerosol-on noiseless pilots. The existing
   baseline Jacobian checks, pilot convergence and fit quality, and finite
   physically valid states are required for this release to proceed.
2. After the pilot passes, run the same launcher with `fit "$release" 0`
   and `fit "$release" 1` in separate persistent sessions. GPU 0 takes
   odd indices and GPU 1 even indices. GPU locks prevent overlap with
   the original workers. Curry can finish the previous batch unchanged.
3. The new outputs are `retrievals_round1/round1p2` or `round1p3`.
   They do not recompute the uncorrected or exact-correction arms.
   Preserve convergence, fit-quality and error flags independently.

CPU verification does not establish GPU retrieval convergence. These
scripts require the actual pilot fits before enabling the full new arm.

## Verified December 9 CPU snapshot

The [CPU observation releases](/home/sanghavi/data/XCO2_RRS_sensitivity/new/diagnostics/round1_lut_cpu_2026-12-09_142959/)
contain all 880 Round 1.2 members and the 69 Round 1.3 members that were
eligible at that snapshot. The 811 unpublished uncorrected inputs were
recorded explicitly. The independent Julia audit reproduced both detector
corrections to within 1.2e-14 in radiance units. Targeted tests include
equal-albedo equivalence, wrong-arm and wrong-member rejection, and
deliberate mutations to the sign, CO2 channels, noise, and albedo.

Round 1.2 leaves 0.0137--0.0219 detector standard deviations RMS relative
to Round 1.1 in the O2 band. A separate interpolation-to-truth-grid
diagnostic differs from the native-grid route by 0.0012--0.0016 detector
standard deviations RMS; it did not replace the production route. These
are observation-space diagnostics, not a result of a retrieval or a
claim of unbiased states.
