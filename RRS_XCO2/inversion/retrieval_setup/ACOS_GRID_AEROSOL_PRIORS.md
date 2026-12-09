# Aerosol truth and proposed height priors for the new ACOS-grid rounds

## Inherited aerosol truth

Use the [previous aerosol scene](../../truth_map/scene_components.dat) for
all new aerosol-on truth cases. Retain the species' microphysics and the
altitude-lognormal extinction profiles. The table lists the continuous
distribution parameters; integrate and normalize each profile over the new
RT layers while preserving its prescribed column AOD. Aerosol-off truth
scenes use zero AOD for every component.

| Component | AOD at 760 nm | Altitude mode [km] | Lognormal median z0 [km] | Profile width in ln(z) |
|---|---:|---:|---:|---:|
| Tropospheric sulfate | 0.1935471100 | 1.2 | 1.525651538 | 0.49 |
| Tropospheric organic carbon | 0.0807084200 | 1.8 | 2.112319568 | 0.40 |
| UTLS sulfate | 0.0057444777 | 12.0 | 12.120602005 | 0.10 |

This uses the previous UTLS profile rather than the earlier candidate ACOS
Gaussian UTLS truth profile. The UTLS height prior center matches this
truth. Use the same AOD and height truth inputs in all three rounds.
For aerosol-on scenes, all three log-AOD prior means and starting states
are now centered on the component truth at 760 nm. This supersedes the
previous ACOS/GEOS-inspired means, without changing the baseline
variances. Aerosol-free truth uses exact zero. Its finite retrieval
prior center and initial state are each the natural log of one
thousandth of the corresponding aerosol-on physical AOD. The baseline
variances are retained. This starts the clear retrieval close to its
zero-AOD truth so that removing an intentionally mismatched aerosol
column is not the focus of the Raman correction comparison. Log-AOD
below -12 is a rough negligible-loading diagnostic, not a hard bound,
Float32 limit, or convergence criterion.

This 2026-12-08 decision supersedes the one-tenth entries in the frozen
truth manifest. Do not rewrite that manifest: its SHA256 identifies
synthetic truth and observations. Generate the retrieval-only AOD prior
file with `build_acos_grid_round1_plan.py --retrieval-aod-priors-from
SCENE_PLAN OUTPUT` and match its scene-plan hash when configuring fits.
Use the same prior in each correction arm within a round. No aerosol
bounds are set by this file.

## Tropospheric height prior

The state coordinate is `u = ln(z0/km)`. Keep the lognormal profile width
`s` fixed and compare the pressure at its altitude mode,
`z_mode = km * exp(u - s^2)`, with the ACOS pressure-center parameter
`x = p(z_mode)/p_s`. This is a center proxy, not a claim that the two
extinction profile shapes are identical. The profile width `s` and the
uncertainty of the retrieved `u` are separate quantities.

The [ACOS v11 prior](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2026EA005360)
has nominal mean 0.90 and standard deviation 0.20 in `x` for each
tropospheric component. Because lognormal altitude profiles cannot have
a below-surface mode, condition this normal on `p_top/p_s < x < 1` for
this candidate. About 30.85% of the original normal lies below the
surface. The conditioned target has mean 0.79817 and variance 0.01944.
The pressure-moment match chooses a Gaussian in `u` such that mapping it
back to `x` reproduces those two moments. It shifts the center relative to
the nominal ACOS prior; it does not reproduce the full native ACOS prior.

The above-ground pressure-moment approximation is the selected method.
Using the archived [p/T/q profile](../../config/oco_grass_3aerosol.yaml)
with a 1000 hPa surface and hydrostatic heights gives these draft values:

| Component | Mean in ln(z0/km) | z0 at that mean [km] | Variance in ln(z0/km) |
|---|---:|---:|---:|
| Tropospheric sulfate | 0.6480 | 1.912 | 0.5760 |
| Tropospheric organic carbon | 0.5679 | 1.765 | 0.5760 |

For comparison, the nominal ACOS center `x = 0.90` maps to an altitude
mode of 0.881 km on this profile. Recheck the numerical match on the
adopted atmospheric profile and validate retrieval behavior at low AOD.

## UTLS aerosol covariance

Match the local ACOS uncertainty in normalized pressure around the
inherited truth altitude, using the same mode-to-pressure mapping as for
the tropospheric aerosols. The corresponding width in log height is
`sigma(u) = 1e-4 / abs(dx/du)`. On the archived atmosphere, the peak at
12 km maps to `x = 0.1905` and `dx/du = -0.3572`. This sets the
Round 1 log-height variance to approximately `7.84e-8`, equivalent to a
width of about 3.4 m in the lognormal median. This direction is nominally
retrieved but strongly prior controlled. ACOS's profile center near
`x = 0.03` is not inherited as the mean.

The Round 1 UTLS log-AOD variance is the ACOS value 3.24, with zero prior
cross-covariance with height. The tropospheric log-AOD variances are 0.25
per component. Round 3 divides the UTLS block by ten for nonzero
stratospheric truth AOD; it no longer changes the prior center from
Round 2. A 755-to-760 nm conversion using fixed microphysics adds a
constant to log-AOD and leaves its variance unchanged. These are design
choices; no executable settings or aerosol bounds were changed here.
