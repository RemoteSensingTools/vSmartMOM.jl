# Running observations

## Round 1: exact correction, 2026-12-09 at 14:05 PST

Preliminary snapshot, not a completed campaign or an operational performance
estimate. Only the uncorrected and exact-correction (Round 1.1) arms are
represented. The imperfect corrections (1.2 and 1.3) have not run.

### Matched comparison

Both arms use the same elastic forward model, retrieved state, priors,
diagonal measurement covariance, and noise realization. Round 1.1 alone
subtracts the true-scene instrument-space Raman discrepancy from its
observation: `y_corr = y - H[I_Cab + I_RRS - I_Rayl]`. The stored paired
observations and prior configuration signatures were checked before matching
fits. No model, prior, constraint, or noise setting was changed for this
diagnostic.

- Error is retrieved minus synthetic truth. The shift is corrected minus
  uncorrected for the same scene and member. Improvement means a reduction
  in absolute error, not just a change in its signed value.
- Compare SIF radiance at 757 nm, surface pressure at the bottom truth
  interface, and the actual dry-air-weighted truth column for XCO2.
- Numeric comparisons use pairs that converged and passed the fit-quality
  check in both arms. Nonconvergence, fit-quality rejection, solver errors,
  and missing partners remain distinct outcomes in the fit ledger.
- Members 1--10 have paired bounded-uniform detector noise. Member 11 is
  noiseless and is tabulated separately. The pooled noisy medians below are
  descriptive of the saved pairs; they are not confidence intervals, an
  equal-scene average, or an estimate for a representative OCO sample.

### Snapshot membership

104 published fit files (53 uncorrected, 51 Round 1.1) all converged and
passed quality at this checkpoint. They provide 51 matched pairs and two
uncorrected fits whose partners had not yet been published. Scene IDs in
this table start with `acos19_`. A published fit dated before
`2026-12-09T14:05:34-08:00` is in this snapshot.

| Scene suffix | Truth regime | Paired members | Published unpaired |
| --- | --- | --- | --- |
| 001, 002, 004, 005 | Aerosol-free, SIF off | 1--11 in each scene | None |
| 003 | Aerosol-free, SIF off | 1--4 and 11 | Uncorrected 5 |
| 006 | Aerosol-free, SIF on | None | Uncorrected 11 |
| 008 | Aerosol-free, SIF on | 11 | None |
| 018 | Aerosol on, SIF on | 11, matched pilot | None |

The main comparison covers five urban, aerosol-free, SIF-off scenes, all
with 1000 hPa truth pressure, the same geometry, and different true CO2
columns. Aerosol-free truth means zero AOD, not that the fitted aerosol
variables are disabled. The three natural-log AOD and three log-height
parameters and both signed SIF parameters remain in the fit.

### Noisy SIF-off, aerosol-free pairs

44 pairs. Every arrow is uncorrected to Round 1.1.

| Quantity | Median signed error | Median absolute error | Improved pairs | Median paired shift |
| --- | ---: | ---: | ---: | ---: |
| SIF at 757 nm [mW m^-2 sr^-1 nm^-1] | +0.220 to -0.006 | 0.220 to 0.033 | 42/44 | -0.226 |
| Surface pressure [hPa] | +0.079 to -0.042 | 0.214 to 0.210 | 23/44 | -0.120 |
| XCO2 [ppm] | -0.098 to -0.041 | 0.1794 to 0.1786 | 27/44 | +0.0576 |

The strongest improvement among these diagnostics is suppression of a
positive SIF artifact. The pressure offset moves downward, but the noisy
median absolute pressure error barely changes. The XCO2 shift is small
relative to the observed spread of errors, not absent: the paired shifts in
this sample are +0.0568 to +0.0588 ppm.

All 44 uncorrected fits overestimate SIF and underestimate surface albedo
throughout the modeled O2 A-band. The median signed band-mean albedo error
is -0.000607 before correction and +0.0000159 in Round 1.1. After correction,
20 of 44 fits still underestimate the band mean, and 12 of 44 underestimate
albedo throughout the band. Here the band mean is the Legendre constant
coefficient $P_0$, which is the uniform mean in wavenumber. The
whole-band test evaluates the quadratic albedo error at both band edges
and at its stationary point when that point lies inside the band. The
co-occurrence of positive SIF and negative albedo errors does not establish
that one causes the other.

### Noiseless checks and limits

- In the five clear, SIF-off noiseless pairs, median absolute SIF error
  falls from 0.2245 to 0.0011 [mW m^-2 sr^-1 nm^-1]; median absolute
  pressure error from 0.1024 to 0.0182 [hPa]; median absolute XCO2 error
  from 0.0509 to 0.0165 [ppm]. All five SIF and pressure comparisons improve;
  four of five XCO2 comparisons improve. All five uncorrected fits also
  underestimate albedo throughout the band; none does after correction.
- The clear, SIF-on noiseless scene 008 also loses most of its positive SIF
  error (+0.224 to -0.001 [mW m^-2 sr^-1 nm^-1]). The observation so far
  is not restricted to recovery of an exactly zero SIF truth. This scene
  also underestimates albedo throughout the band before correction but
  not after it.
- The aerosol-on, SIF-on noiseless pilot (018) improves SIF and XCO2, but
  its absolute pressure error grows from 0.021 to 0.055 [hPa]. Despite
  positive uncorrected SIF error, it has a slightly positive uncorrected
  band-mean albedo error. One pilot is not evidence of the typical aerosol
  response.
- SIF, pressure, and CO2 are fitted together. Their paired shifts do not
  show that the change in SIF causes the pressure shift, or that the CO2
  effect is direct or absent. A matched comparison with SIF magnitude fixed
  to truth in both arms is the planned follow-up, not part of this snapshot.
- None of the 37 directions was removed from the state or truncated in
  the optimal-estimation solve. Strong prior constraints, especially the
  UTLS height and SIF slope priors, still limit what can be attributed to the
  spectra. This subsection does not infer retrieval uncertainty or
  independence from the noiseless results.

## Round 1: aerosol-on urban follow-up, 2026-12-09 at 15:12 PST

This later snapshot uses 13 matched passing pairs at total AOD$_{760}=0.28$.
Scenes 012 and 013 contributed six and four noisy pairs, respectively,
and one noiseless pair each, all with SIF off. Scene 018 contributed the
one noiseless SIF-on pair. No matched noisy SIF-on pairs were available.
Each noisy pair uses the same detector noise realization in both arms.
This is a descriptive comparison of the available pairs, not an average
over all scenes or a test of how the effects change with aerosol loading.

| SIF truth and noise | Pairs | Median SIF error at 757 nm [mW m^-2 sr^-1 nm^-1] | Median band-mean albedo error | Median CO2 profile RMSE [ppm] |
| --- | ---: | ---: | ---: | ---: |
| Off, noisy | 10 | +0.117 to -0.017 | +0.000050 to +0.000147 | 1.234 to 1.051 |
| Off, noiseless | 2 | +0.123 to -0.0114 | -0.000001 to +0.000111 | 0.507 to 0.304 |
| On, noiseless | 1 | +0.123 to -0.0107 | +0.000003 to +0.000111 | 0.335 to 0.108 |

Arrows are uncorrected to exact correction (Round 1.1). Signed errors
are retrieved minus truth. The profile metric is the RMSE of the 19 CO2
layer mixing ratios weighted by the archived truth dry-air fractions, not
the absolute error in column-averaged XCO2. The profile metric improved
in all three noiseless pairs and eight of ten noisy pairs. The absolute
column error improved in nine of ten noisy pairs.

All 13 uncorrected fits overestimated SIF, but none of the three
noiseless fits and only five of ten noisy fits underestimated albedo
throughout the band. After correction, the albedo is above truth
throughout the band in all three noiseless pairs and five of ten noisy
pairs. Seven noisy SIF-off fits retrieve negative SIF, and five of those
also overestimate the band-mean albedo. In the SIF-on pilot the retrieval
changes from 0.623 to 0.489 [mW m^-2 sr^-1 nm^-1] against a truth of 0.500:
the error is negative, but the retrieved SIF is still positive. Negative
SIF also occurs in clear-sky fits, and the corrected noiseless observations
match the archived Rayleigh spectra exactly in all three aerosol-on scenes.
The sign reversal does not imply over-subtraction of Raman in the
observation or establish that one retrieved parameter drives another.

The organic-carbon log-median height is less well constrained than the
tropospheric sulfate height despite equal prior widths in log height.
Its detector-noise-weighted height Jacobian has roughly half the norm
for equal changes in log height. In the corrected noiseless fits, the
local posterior log-height standard deviation is about three times
larger, and the posterior correlation with its own log-AOD is about
-0.86. This points to ambiguity between height and loading, not a known
retrieval error bar across scenes. For the three noiseless fits, the
median retrieved organic-carbon height increased from 1.87 to 1.99 km,
closer to the 2.11 km truth. The more tightly constrained UTLS sulfate
height is not a useful reference for comparing data sensitivity.

[Snapshot, pair inventory, and diagnostic script](/home/sanghavi/data/XCO2_RRS_sensitivity/new/diagnostics/aerosol_urban_pairs_2026-12-09_151219/)

## Round 1: noisy aerosol-on, SIF-on urban pairs, 2026-12-09 at 16:58 PST

Scenes 016 and 017 now have all ten matched passing noisy pairs each.
Both use the same urban surface, AOD$_{760}=0.28$, and true SIF of
0.500 [mW m^-2 sr^-1 nm^-1] at 757 nm; their true columns are 395 and
397.5 ppm, respectively. The noiseless member of each scene is held
separate. This follow-up uses the same paired detector noise, retrieval
configuration, and truth comparisons as the earlier snapshot.

| Scene | Median SIF error at 757 nm [mW m^-2 sr^-1 nm^-1] | Median band-mean albedo error | Median CO2 profile RMSE [ppm] | Profiles improved |
| --- | ---: | ---: | ---: | ---: |
| 016 | +0.119 to -0.015 | -0.000251 to -0.000172 | 1.093 to 1.004 | 9/10 |
| 017 | +0.143 to -0.003 | -0.000327 to -0.000175 | 1.079 to 0.892 | 7/10 |

Arrows are uncorrected to Round 1.1. Signed errors are retrieved minus
truth. The profile RMSE uses the 19 layer mixing ratios and the archived
truth dry-air weights. Absolute column XCO2 error improves in seven of
ten pairs in each scene, but its median is nearly unchanged in scene 017
(0.2923 to 0.2927 ppm).

All 20 uncorrected fits overestimate SIF. Correction lowers SIF and
raises the A-band mean albedo $P_0$ in every pair. In Round 1.1, SIF is
below truth in seven pairs for 016 and five for 017, while the median
albedo error remains negative in both scenes. Albedo is above truth
throughout the band in four corrected fits for 016 and three for 017.
Both noiseless controls show SIF below truth together with albedo above
truth throughout the band. Only four noisy pairs for 016 and one for
017 show that joint pattern. The shifts are consistent in these two
scenes, but the signs of the final errors are not. The profile improvement
persists in most pairs in both scenes; neither result establishes the
response for other surfaces, geometries, or aerosol loadings.

[Two-scene summary and exact pair inventory](/home/sanghavi/data/XCO2_RRS_sensitivity/new/diagnostics/aerosol_urban_016_017_2026-12-09_165755/)

## Round 1: clear, SIF-off rural versus urban, 2026-12-09 at 17:47 PST

The snapshot compares 24 matched passing pairs per surface: ten each
at 395 and 397.5 ppm true XCO2, and four at 405 ppm. The 400 and
402.5 ppm rural fits were not yet available. Within each scene and member,
both retrieval arms use the same detector noise. Across surfaces, we
balance the available member counts at each true XCO2, but the noise
draws differ. The three noiseless controls per surface are separate.

| Median signed error or profile metric | Urban | Rural |
| --- | ---: | ---: |
| SIF error at 757 nm [mW m^-2 sr^-1 nm^-1] | +0.220 to -0.006 | +0.290 to +0.011 |
| Surface pressure error [hPa] | +0.055 to -0.066 | -0.062 to -0.030 |
| Column XCO2 error [ppm] | -0.074 to -0.017 | -0.014 to -0.028 |
| A-band mean albedo error | -0.000607 to +0.000015 | -0.000815 to -0.000020 |
| CO2 profile RMSE [ppm] | 1.199 to 1.219 | 0.947 to 0.942 |

Arrows are uncorrected to Round 1.1. Signed errors are retrieved minus
truth. Profile RMSE is dry-air weighted across the 19 layers. The rural
noiseless uncorrected SIF bias exceeds urban by about 0.052
[mW m^-2 sr^-1 nm^-1] at each of the three shared XCO2 values.

The pressure and column XCO2 shifts reverse between the surfaces.
Correction lowers pressure and raises XCO2 in every urban noisy pair;
it raises pressure and lowers XCO2 in every rural noisy pair. The same
directions occur in the noiseless controls. The paired median shifts
are -0.120 and +0.031 hPa for pressure and +0.057 and -0.014 ppm for
column XCO2 (urban and rural, respectively). The CO2 profile RMSE
changes little in either sample.

The uncorrected median A-band albedo underestimate is larger in absolute
terms for rural, but smaller relative to its true band-mean albedo
(0.19% rural versus 0.22% urban). The absolute band-mean albedo error
shrinks in 23 of 24 pairs per surface. The rural spectrum is brighter
in the A-band ($P_0=0.432$ versus 0.272) but darker in the strong CO2
band ($P_0=0.134$ versus 0.218). The pressure and CO2 shifts therefore
cannot be attributed to A-band brightness alone from this comparison.

[Paired snapshot and diagnostic script](/home/sanghavi/data/XCO2_RRS_sensitivity/new/diagnostics/clear_rural_urban_2026-12-09_174653/)

## Round 1.2: observation-space check, 2026-12-09

Across all 80 truth scenes, the audited Round 1.2 candidate leaves
**0.014--0.022 detector standard deviations RMS** relative to the exact
Round 1.1 correction. This is the per-scene RMS over the 934 O2 A-band
detector channels of the difference between the two detector-space
corrections, divided channel by channel by the original detector noise
standard deviation. It uses the same instrument grid and diagonal detector
variances as the retrieval. The unrounded scene extrema are approximately
0.01369 and 0.02193.

This confirms a small but nonzero observation mismatch. It does not
establish the magnitude, sign, or significance of any retrieved-state
response. No Round 1.2 fits were used in this check. The
[audited observation release](/home/sanghavi/data/XCO2_RRS_sensitivity/new/diagnostics/round1_lut_cpu_2026-12-09_142959/round1p2/)
records the scene-level comparisons.

![Round 1.2 minus Round 1.1 observation residual versus wavelength in detector-noise units, in four panels for aerosol and SIF truth.](figures/round1p2_minus_round1p1_detector_residual.png)

**Detector-space comparison.** The figure shows the signed Round 1.2
minus Round 1.1 noiseless observation divided by the original detector
noise standard deviation at each wavelength. Round 1.2 uses the clear-sky
correction at true albedo; Round 1.1 uses the exact scene correction.
Colors distinguish the four surfaces, and the five CO2 columns have
identical curves within each surface and aerosol/SIF combination. Thus
all 80 scenes are represented by 16 distinct curves. The largest absolute
channel residual is about 0.056 detector standard deviations. These are
not fitted residuals or retrieved-state errors.

[Vector figure](figures/round1p2_minus_round1p1_detector_residual.pdf) |
[Plot source, channel data, and provenance](/home/sanghavi/data/XCO2_RRS_sensitivity/plots/round1p2_detector_residual_2026-12-09_145140/)

## Provenance

The 14:05 retrieval checkpoint uses the Round 1 study branch and the existing
[run manifest](/home/sanghavi/data/XCO2_RRS_sensitivity/new/retrievals_round1/provenance_2026-12-09/round1_run_manifest.json).
The fit files are in the
[`uncorrected`](/home/sanghavi/data/XCO2_RRS_sensitivity/new/retrievals_round1/uncorrected)
and [`round1p1`](/home/sanghavi/data/XCO2_RRS_sensitivity/new/retrievals_round1/round1p1)
directories. The scene/member table fixes the sample as the batch fills in.
This observational note does not adopt a scientific change or authorize
new simulations.
