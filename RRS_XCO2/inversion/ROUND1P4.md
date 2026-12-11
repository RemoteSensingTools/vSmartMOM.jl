# Round 1.4: joint detector registration and Raman LUT correction

## Experiment and hold points

Two new fits share a warped observation, the forty-parameter state and
its priors: `warped_rayleigh` uses elastic Rayleigh RT, while `round1p4`
adds a clear-sky, SIF-off A-band LUT difference at each trial state.
Neither fits the archived unwarped baseline observation. Neither uses
a Raman-active RT Jacobian. Prior versions and their source are unchanged.

For a nominal detector wavelength in [nm], let
`u = (lambda - 765)/7`. The absolute trial center is
`lambda + d0 + d1*u + d2*u^2`, with all three d's in [nm].
Both fits initialize at zero and have zero prior means for the three
terms, equivalent to (a_x,b_x,c_x) = (0,1,0). Their independent positive
definite dispersion covariance and bounds must be supplied in a separate
frozen file. The physical prior block, including SIF and aerosol priors,
is the original 37-dimensional Round 1 block. No prior cross-covariance
with dispersion is assumed. The hidden injection file is not read by the
fit program. Physical and spectral truth must only meet the fit products
in analysis, except where the baseline experiment already uses physical
truth in its priors.

The author approved the primary 4 pm warp and shared dispersion prior on
2026-12-11. The primary mapping is a pure scaling by `1 + 0.004/765`
(4 pm at 765 nm, 3.96--4.04 pm across 758--772 nm), with zero injected
curvature. It is a flight-scale registration perturbation motivated by
Sun et al. (2017), Fig. 10, doi:10.5194/amt-10-939-2017, not a typical
residual for the four nadir orbits. The orbits' A-band preprocessor
dispersion multipliers give 95th percentiles of absolute displacement
0.28--0.43 pm at 765 nm, among outcome-1 soundings. The shared independent
prior widths are (16,4,4) pm with bounds +/-3 sigma. The offset width is
0.4 FWHM (O'Dell et al., 2018, Table 2); the other widths are choices
for this study, not calibration estimates. The two-scene test injection
file remains software validation only and is not part of production.

## Forward and observation operators

The generating value for each A-band channel is the archived high-resolution
Cabannes + RRS Stokes signal integrated by the existing synthetic Gaussian
slit (0.040 [nm] FWHM; six-sigma support) centered once on the hidden warped
grid. The representative analyzer is unchanged (`M11 I - M12 Q + M13 U`,
without throughput normalization). Convert per wavenumber to per [nm]
using `1e7/lambda^2` on the native physical grid. Copy archived uniform
noise by detector index, with the original diagonal detector covariance,
and copy both CO2 bands byte for byte. No resampling of noisy radiances.
At zero warp the builder verifies detector closure and preserves the
original measurement exactly.

In the forward model, use the exact signed Rayleigh solver and native
grids for the original scene, with its original full-state tangents.
Only the A-band detector evaluation uses warped centers. The additive
correction is `Cabannes + RRS - Rayleigh`, using the pinned 12-layer
LUT at the fixed reference pressure 1000 [hPa], SZA 30 degrees, nadir and
RAz zero. The 19-layer elastic model retains fitted pressure, aerosols,
SIF and CO2. The correction has no tangent for these other state variables.
In an orbit application, selecting a fixed LUT pressure from terrain
requires a reference meteorological pressure profile; that is not part
of the synthetic campaign.

Evaluate the A-band albedo polynomial on native LUT wavenumbers with the
same physical anchor as the A-band Rayleigh model. Interpolate before
convolution, as in Round 1.3. The albedo derivative is the LUT interval
slope times the three existing Legendre basis terms. Use a right-sided
derivative at an interior LUT knot and left at the upper edge. Gaussian
center derivatives include the normalization derivative and apply to
both Rayleigh and the added correction. At six-sigma entry/exit of a
discrete native node the derivative is understood locally; tests check
practical centered finite differences at the supported spectral resolution.

Both arms use the same model domain. No clipping, extrapolation, silent
fallback or replacement by a fit with some coefficients fixed. An
out-of-domain trial terminates that attempt with an explicit failure
flag; the signed solver is not changed to introduce a new constrained
step policy. A pilot with such a failure does not open the gate. Chi-square,
convergence, and nonconverged attempts remain distinct. Saved posterior
products are local OE covariances, not calibrated coverage for incorrect
LUT physics or bound-clipped intervals. The rank/SVD and the dispersion
averaging-kernel diagonal are diagnostics only; no directions are truncated.

## Four-orbit audit

`audit_acos_round1p4_orbits.jl` matches the four Nadir L1B/L2 archives by
sounding ID, takes outcome 1, checks finite positive spacings, and reports
fitted-minus-prior offset and stretch on the centered prior wavelength
basis. It compares the archived A-band wavelengths on 128 systematically
spaced soundings per orbit with both the L1B footprint polynomial and
the bare affine expression. This is a convention check, not a Doppler
fit or a measurement of residual curvature.

| Orbit | Matched quality soundings | 5th--95th offset [pm] | 5th--95th stretch [pm] |
|---|---:|---:|---:|
| Amazon/TallVeg | 1,513 | -0.122 to 0.238 | -0.119 to 0.049 |
| Himalayas | 856 | -0.207 to 0.338 | -0.088 to 0.086 |
| Sahara | 2,409 | -0.181 to 0.182 | -0.067 to 0.061 |
| Andes | 668 | -0.111 to 0.383 | -0.128 to 0.066 |

The median RMS of the tabulated wavelengths relative to the raw L1B
polynomial is 0.06--0.13 [pm] by orbit. The difference from the bare
affine reconstruction is roughly 1.1 [nm] RMS, with a nearly common
quadratic component of about -440 [pm]. Neither that component nor a
difference from a synthetic uniform grid is evidence of a true residual
calibration warp. The empirical fitted-minus-prior differences are also
not an independent measurement of calibration error. Orbit-scale cases
and nonzero-curvature stress tests remain separate possible comparisons.

## Reproduction

Use `round1p4_primary_injections.toml` and `round1p4_dispersion_prior.toml`
for the approved primary case. Start by setting the original signed Round
1 environment, then choose
explicit, non-overlapping output paths. Use the separate OCORaman Julia
environment (HDF5) only for the orbit audit.

```sh
julia --project="$OCO_PROJECT" audit_acos_round1p4_orbits.jl "$ORBIT_DIR" orbit_audit.toml
julia --project="$ROUND1_OUT/env" test_acos_round1p4.jl "$ROUND13_RELEASE"
julia --project="$ROUND1_OUT/env" prepare_acos_round1p4.jl "$ROUND13_RELEASE" injections.toml "$OBS14"
julia --project="$ROUND1_OUT/env" run_acos_round1p4.jl pilot "$ROUND13_RELEASE" "$OBS14/observations" prior.toml "$FIT14" 1
julia --project="$ROUND1_OUT/env" run_acos_round1p4.jl pilot "$ROUND13_RELEASE" "$OBS14/observations" prior.toml "$FIT14" 18
julia --project="$ROUND1_OUT/env" run_acos_round1p4.jl fit "$ROUND13_RELEASE" "$OBS14/observations" prior.toml "$FIT14" SCENE_IDS
julia --project="$ROUND1_OUT/env" summarize_acos_round1p4.jl "$OBS14" "$FIT14" comparison.csv
```

Both pilots can run on separate GPUs and publish disjoint reports. The
pilot-only `launch_acos_round1p4_pilot.py` assigns the clear pilot (001)
to Wurst and the aerosol-on pilot (018) to Curry, waiting for the first
device on its host with a finished Round 1.3 predecessor and a free lock.
It does not launch production.
The
fit command requires both passing, source-matched reports and checks
their product hashes. Pilot member 11 is reused by the full fit.
Fit products pin the Git commit, driver signature, blind observation
manifest, dispersion prior file and LUT by hash. Run the pilots and full
batch from the same committed version.
The production prior TOML has exactly `schema =
"acos19-round1p4-dispersion-prior-v1"`, `covariance_nm2` (three numeric
rows), `max_abs_nm` (three positive bounds), and `rationale` (nonempty).
Keep the prior independent of the chosen injection values. See the test
fixture for the separate injections schema. Use the original archive
environment and external asset settings, and disjoint scene lists per
GPU. The standard signed check directory stays at the original location.

Pair the outputs by scene and noise member, compare the two arms against
truth in the existing physical-state plots, and add recovered grid
errors, convergence, and posterior dispersion diagnostics. Also show the
zero-injection result and preserve failures in the denominators. Do not
compare warped Round 1.4 directly to an unwarped baseline as the primary
estimate of correction benefit.

## Float32 production qualification, 2026-12-11

The author approved the full batch after the matched scene 018, member 11
precision test. The gate compares the linearized and forward-only detector
spectra by band, as RMS in detector-noise standard deviations. Use 0.03
for Float32 and keep 0.005 for Float64. Log Float32 evaluations between
0.005 and 0.03; an evaluation at or above its gate is still an explicit
solver failure. This changes neither the optimizer rules nor which spectrum
is fitted. The 40 directions, priors, bounds, noise, and LUT are unchanged.

Both Float32 and Float64 arms converged. The Float32 maximum was 0.02020
(Rayleigh control) and 0.01220 (Raman correction). The change in the
inferred Raman effect between precisions was 0.00133 [ppm] for XCO2,
0.00180 [hPa] for pressure, and 0.00032 [mW m^-2 sr^-1 nm^-1] for A757.
This is one noiseless aerosol/SIF-on scene, not a batch-wide accuracy
claim. The three weakest likelihood directions are primarily vertical
CO2 structure; no singular directions were removed.

`launch_acos_round1p4_batch.py` prepares a fresh output directory and
validates the earlier clear pilot and matched precision evidence. Its four
member-11 pilot products are hash-pinned links, keeping their original
solver identity. The remaining 1,756 fits carry the new committed revision.
Workers use Wurst for odd scenes and Curry for even scenes, GPU 0 for
aerosol-on and GPU 1 for clear sky, with disjoint scenes and exclusive GPU
locks. The launcher does not retry an unexpected solver failure silently.
