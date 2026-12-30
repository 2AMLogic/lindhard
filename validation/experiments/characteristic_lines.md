# Absolute Al and Ti K-series yield (#567)

Cases fixed before the simulation: 15 keV point electrons on polished thick
Al and Ti, 45° incidence. Score photons in the An et al. specular detector
(45° from the outward normal, 0.00335 sr, 2 mm active radius). Both cases
use the unresolved Kα + Kβ group, including its scattered photons in the
window. Use the published absolute intensities in Al15.TXT and Ti15.TXT
(divide the tabulated values by ten). The integration and continuum sidebands
are in keV:

| Target | Line window | Left sideband | Right sideband | Last non-K optical knot (eV) |
|---|---|---|---|---:|
| Al | 1.18–1.92 | 1.00–1.18 | 1.92–2.10 | 1549.996 |
| Ti | 4.15–5.30 | 3.90–4.15 | 5.30–5.55 | 4966.3 |

Integrate the line window by the trapezoid rule with linearly interpolated
endpoints. Subtract a linear continuum through the mean intensity in the
two sidebands at their midpoints. Estimate extraction sensitivity by repeating
with the outer half of each sideband and by moving both line-window edges
inwards one channel. Take the largest absolute shift. Combine it in
quadrature with the data article's upper 9% uncertainty. The paper gives no
per-channel covariance. Compare differential yields in photons/(electron sr)
and multiply both by the same aperture for photons/electron.

Use the optical and elastic inputs of #566. Retain all measured optical
knots through the last pre-K-edge knot only. The remaining optical channel
therefore omits non-K losses above the edge. Use the existing hydrogenic K
channel for the K contribution. Follow 1,000,000 primaries per target with
seed 1, cutoff 50 eV, single-pole Penn, Mott/Salvat DHFS, relaxation on,
bremsstrahlung and ordinary secondaries off. Use the finite-disk next-event
estimator of #566 with isotropic source directions, scoring photon number.
Estimate Monte Carlo standard errors over independent primary histories.
The point-estimate gate for each simulated/measured ratio is [0.75, 1.25].
