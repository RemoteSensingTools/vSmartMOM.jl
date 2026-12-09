# SIF reference for the new ACOS-grid rounds

Use **757 nm** for the surface SIF reference wavelength in all three new
rounds. `A757` is the surface energy radiance per wavelength at 757 nm
[mW m^-2 sr^-1 nm^-1]. Use `nu_ref = 1e7 / 757` [cm^-1]. This choice does
not change the aerosol AOD reference wavelength or any legacy retrieval.

Use the [ACOS SIF spectral shape, Eq. 3-54](https://docserver.gesdisc.eosdis.nasa.gov/public/project/OCO/OCO_L2_ATBD.pdf#page=57):
the photon radiance per wavelength relative to its value at 757 nm is
`1 + gamma * (nu - nu_ref)`, with `gamma_truth = 0.0018` [(cm^-1)^-1].
After converting photon to energy radiance and wavelength to wavenumber
density, the surface source on the RT grid is

```text
Lnu(nu) = (757^2 / 1e7) * A757 * (nu_ref / nu) * (1 + gamma * (nu - nu_ref))
```

The SIF-on truth and prior mean are both `A757 = 0.5` in the units above.
For isotropic upwelling radiance the hemispheric flux at 757 nm is
`(pi sr)*A757 = pi/2` [mW m^-2 nm^-1], including the cosine projection.
Use `pi*Lnu` as the prescribed surface source in the solver.
For SIF-off truth and its amplitude prior mean use
zero. At the SIF-on truth the local energy-radiance slopes at 757 nm are
`dL_lambda/dlambda = -0.01636597` [mW m^-2 sr^-1 nm^-2] and
`dL_nu/dnu = 4.940542e-5` [mW m^-2 sr^-1 (cm^-1)^-2].

The new baseline retrieves `(A757, gamma)`, with independent priors centered
on truth, `sigma(A757) = 0.3` in the units above and `sigma(gamma) = 7e-6`.
The known-amplitude rounds fix `A757` at its true value. They retain `gamma`
for nonzero SIF and omit it from the active state when `A757 = 0`, where the
surface spectrum is identically zero for every `gamma`.

This is a new truth normalization, not a re-anchoring of the legacy
0.5 [mW m^-2 nm^-1] angular integral at 760 nm. If an adapter reports a
local energy-radiance slope at the reference, use
`dLnu/dnu|ref = (757^2 / 1e7) * A757 * (gamma - 1/nu_ref)`; this derived
slope is not an independent prior coordinate.

This specifies the new campaign only. The legacy executable defaults and
archived products are unchanged. The new truth and retrieval paths will
need a forward-spectrum and Jacobian check when implemented.
