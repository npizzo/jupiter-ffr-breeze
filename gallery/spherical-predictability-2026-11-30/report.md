# Yin–Yang predictability tests

November 30, 2026 · Short diagnostic campaign · Prepared for scientific feedback

The rotating balanced-flow control passes through 3 a/U. The matched twin grows apart, but its final spread at the same overlap locations is about 2,200 times smaller than the panel disagreement. This test does not justify dismissing the visible grid imprint as ordinary predictability error; turbulent coupling remains unvalidated.

## Rotating balanced-flow control

The model is the same dry, compressible, neutral shallow spherical shell: radius 10⁶ m, depth 10⁴ m, speed scale 10 m/s, N64 with halo 5 and overlap 6, eight vertical cells, WENO5, 20-second step, traditional spherical Coriolis, and the repaired split acoustic treatment (acoustic CFL 0.5, forward weight 0.65, thermal-divergence damping coefficient 0.1). No forcing or physical viscosity was added. Ω = 10⁻⁵ s⁻¹, so Ωa/U = 1. The target is 3 a/U, unchanged from the test plan.

The initial geographic velocity is u = U cos(latitude), v = w = 0. With uniform potential temperature 300 K, the surface temperature is 300 + (ΩaU + U²/2) cos²(latitude)/cp. Hydrostatic density and matching surface pressure provide the neutral gradient-wind equilibrium. This tests a known rotating smooth state, not turbulent fidelity or long-time degree-two selection.

At 3 a/U, relative velocity point-L2 error is **0.002288604**, maximum velocity error **0.05423949 m/s**, and K/K(0) **0.9999741674**. Point-L2 retains redundant overlap; it is not an owned-volume norm. The reference is the original analytic state throughout any checkpoint continuation.

| Preset check | Result |
|---|---|
| Reached 3 a/U | PASS |
| Velocity point-L2 error < 1% | PASS |
| Potential-temperature error < 10⁻⁶ K | PASS |
| Maximum velocity error < 0.5 m/s | PASS |
| Global mass with fixer: relative error < 10⁻¹⁰ | PASS |
| Kinetic-energy change < 1% | PASS |

[Watch the rotating control](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/media/rotating-control.mp4). The movie shows vorticity above saved tracer at 625, 4375, and 9375 m, with fixed scales. Vorticity in the movie is derived from geographic remapped velocity; the separate native audit avoids this operation.

## Matched twin comparison

Both matched trajectories completed 3 a/U. At common overlap locations, the baseline panel-to-panel horizontal-vector RMS difference is 1.30953 m/s, while the baseline-to-twin RMS difference is 0.000587819 m/s. The native owned three-depth twin RMS grows from 9.9808×10⁻⁶ to 0.00112286 m/s. Thus there is perturbation growth, but it does not reproduce the much larger panel mismatch in this experiment. The late movies remain visually very similar and retain patch-shaped transitions in the remapped vorticity. A remapped seam does not by itself locate the underlying error source. The imposed perturbation has a different spectrum from interpolation error and is not exactly balanced, so this single realization does not prove which mechanism is responsible or rule out every predictability contribution. The original acceptance checks remain in force.

The pair uses the original inviscid mixed-degree-4–6 flow with its original 1% vertical modulation and identical solver settings. The second member adds a globally defined toroidal perturbation in degrees 8–12, seed 20261130, targeting continuum horizontal-vector RMS 10⁻⁵ m/s. It is sampled consistently on both panels, is independent of height, and leaves pressure and density unchanged to roundoff. It is not an exactly balanced perturbation. The recorded coefficients multiply the vorticity basis scaled by radius; their physical-vorticity coefficients are those values divided by a.

The measured initial native owned three-depth vector error is **9.980797e-06 m/s**; at 3 a/U it is **0.001122862 m/s**. At identical common-overlap points, final baseline panel disagreement is **1.309529 m/s**, and final twin spread is **0.000587819 m/s**.

| Time (a/U) | Panel disagreement (m/s) | Twin spread at same overlap points (m/s) | Native owned twin RMS (m/s) |
|---:|---:|---:|---:|
| 0 | 3.94742e-05 | 9.78712e-06 | 9.9808e-06 |
| 1 | 0.0909491 | 1.46808e-05 | 1.58427e-05 |
| 2 | 0.55232 | 8.72056e-05 | 8.62807e-05 |
| 3 | 1.30953 | 0.000587819 | 0.00112286 |

The panel mismatch already reaches 0.09095 m/s at 1 a/U, while the matched-overlap twin error remains 1.468×10⁻⁵ m/s. The two curves therefore differ well before the final snapshot. Both runs end at K/K(0) ≈ 0.873 and ΔLz/(M a U) ≈ 3.55×10⁻⁴. Their nearly identical integral histories do not demonstrate physical fidelity.

These are vector norms and are not interchangeable with the earlier u-component-only screen. Native errors use exact ownership/area weights and the three saved heights, not a full-volume norm. The spectrum is longitude wavenumber m, not spherical harmonic degree n, and excludes latitudes beyond ±85°. The derivative comparison includes full mass-flux divergence so vertical circulation is not mislabeled as acoustic compression. The plotted axial angular momentum includes the planetary contribution Ωa² cos²(latitude); the stored transverse components are relative-frame quantities and are not used as total-angular-momentum tests.

Both runs share the same possible coupling defects. One perturbation realization, with a different initial spectrum and amplitude from the panel interpolation discrepancy, cannot decide between correct coupling and a shared instability. No ratio near one is adopted as an acceptance threshold. Initial adjustment is retained in the records, and no Lyapunov exponent is claimed.

![Twin comparison](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/figures/twin-comparison.png)

![Native derivative errors](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/figures/twin-derivative-errors.png)

[Baseline movie](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/media/baseline.mp4) · [Perturbed-twin movie](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/media/twin.mp4). Both have three actual heights, vorticity above tracer, and the same fixed scales across members, times, and heights.

The displayed tracer is the saved tracer density. Its shared remapped range is −0.02717 to 1.02342; negative values are retained rather than clipped. This audit does not localize whether those undershoots originate before or during remapping.

## Decision after these tests

Keep the long turbulent continuation on hold. The next priority is to measure how panel differences enter and grow: compare the discrete tendencies on the same initial physical state, then account for acoustic exchange and conservation-fixer work. A follow-up perturbation matched to the interpolation-error spectrum would test predictability more directly. Defer a viscosity or damping sweep until those measurements can distinguish improved resolution or reduced error injection from simply suppressing the symptom. These are proposed next steps; no additional simulation has been launched.

## Native-panel and conservation audit

This audit tests the proposed explanation that chaotic amplification of small interpolation differences contributes to Yin–Yang overlap disagreement. It uses existing saved states; it does not change the simulations or establish that the coupling is correct.

The inviscid, diffusive, and nonrotating smooth cases are GPU jobs 2445121, 2452834, and 2446456. Their common grid is N64, halo 5, overlap 6, with eight vertical cells. CPU analysis job 2492751 completed on Unity. Three actual heights are sampled: 625, 4375, and 9375 m.

## Findings

The late inviscid disagreement is broad across the overlap. The displayed profile does not show a narrow maximum at the Yin panel's physical-interior edge. It also does not show the simple monotonic increase toward the overlap interior proposed in the diagnosis. Spatial averages alone cannot distinguish a distributed coupling error from amplification by the evolving flow.

Native single-panel vorticity, computed before remapping, does not show an unambiguous persistent spike at the other panel's edge in these profiles. These are area-weighted RMS profiles, not a proof that smaller localized features are absent. The smooth control's native profile is nearly unchanged over time.

**The native field maps reveal substantial horizontal divergence throughout the turbulent panels.** Follow-up CPU jobs 2493228 and 2493286 rendered the maps and measured exact ownership-weighted norms. At 3 a/U, horizontal-divergence RMS divided by vertical-vorticity RMS is:

| Case | 625 m | 4375 m | 9375 m |
|---|---:|---:|---:|
| Inviscid | 1.251 | 0.588 | 1.473 |
| Diffusive | 0.944 | 0.397 | 1.178 |
| Nonrotating smooth control | 0.0104 | 0.000569 | 0.0144 |

The inviscid and diffusive initial ratios are approximately 0.000136 at all three heights. This growth is present in native derivatives, before stitching. It means the late field should not be assumed to remain nearly horizontally nondivergent. It does **not** by itself identify acoustic modes, prove an acoustic instability, or measure a compressive kinetic-energy fraction: those require additional decomposition and budget information. The smooth control also has a small but nonzero divergence at late times.

**Including vertical mass transport substantially changes the interpretation.** Follow-up CPU job 2493416 reconstructed the vertical flux from the same checkpoints, checked the zero normal mass flux at the top and bottom, and evaluated the full divergence on the uniform shallow-shell vertical grid. At 3 a/U, for the inviscid run:

| Norm divided by vorticity RMS | 625 m | 4375 m | 9375 m |
|---|---:|---:|---:|
| Horizontal velocity divergence | 1.251 | 0.588 | 1.473 |
| Full velocity divergence | 0.0663 | 0.3147 | 0.1049 |
| Full mass-flux divergence divided by density | 0.00227 | 0.00139 | 0.00306 |

The full mass-flux residual is small compared with the individual horizontal contribution. This is consistent with nearly mass-balanced vertical circulation in the stratified shell. It is not evidence that the horizontal-divergence pattern is itself an acoustic instability. Full velocity divergence need not vanish in a density-stratified flow. The local reconstructed mass-flux residual, global fixer correction, and acoustic energy exchange remain distinct quantities; these snapshots do not close an energy budget or establish a correct turbulent solution. The twin analysis therefore includes horizontal divergence, vorticity, full velocity divergence, and density-normalized full mass divergence.

The reconstructed instantaneous owned mass-divergence budget is nonzero. At time 3 a/U, its signed value multiplied by a/U and divided by total mass is:

| Case | Instantaneous fractional loss per a/U |
|---|---:|
| Inviscid | 0.0013217002 |
| Diffusive, ν = κ = 10⁴ m²/s | 0.0008946781 |
| Nonrotating smooth control | 0.0000109098 |

For the inviscid case this is an instantaneous rate of about 0.132% of mass per a/U, not a measured cumulative loss. The global conservation fixer can maintain total mass despite this underlying flux imbalance. An independent sum over ownership-weight changes at faces agrees with the cell-divergence sum to the specified numerical tolerance. This establishes the reconstructed spatial budget, not the historical cumulative correction or its energy effect.

## Method and limits

- Edge distance is logical-cell distance to the panel's physical-interior boundary. It is distinct from the ownership boundary used to construct a global map.
- The native derivative profiles use the pinned operators, halo reconstruction, and installed normal-face repair. They do not differentiate stitched velocity.
- Profiles across the other panel's boundary exclude cells within two cells of the local panel's edge.
- The overlap differences interpolate each panel independently at identical geographic points.
- No acceptance threshold is relaxed by this audit. The rotating balanced control and matched twin comparison are separate tests.
- Neither chaotic twin growth nor absence of a spike would close the acoustic-energy budget or rule out a defect shared by both runs.

Machine-readable results are in `report.json`, `native-norms.json`, and `full-divergence-norms.json`; figures include `distance-profiles.png` and the six `*-native-*.png` maps. Full derived arrays remain on Unity in `sphere-native-predictability-2492751` and `sphere-native-full-divergence-2493416` within the registered scratch workspace, which expires December 27, 2026.


![Distance profiles](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/native/distance-profiles.png)

## Provenance, costs, and remaining limits

The rotating control passed CPU job 2492779 and nine GPU checks in 2493049. Its A16 allocation was stopped after 46m22s because measured startup plus integration would exceed the unextendable 1h reservation. CPU continuation job 2493884 restored an actual GPU checkpoint exactly and gave identical direct/restarted evolution. A100 job 2494331 continued from 1.6 a/U to 3 a/U in 25m33s; review 2494343 passed. Completed control usage is 71m55s of GPU wall time. Twin CPU job 2493164 and actual-GPU initialization/restart checks passed. GPU job 2495464 completed both 3 a/U members on the same A100, using 70m03s of allocation time; the two integration timers were 21m02s and 21m35s. Total campaign GPU usage is 2h21m58s, below the 3h cap. The baseline final kinetic-energy ratio exactly reproduces the earlier wide-overlap run’s recorded value. Both final mass errors are 4.44×10⁻¹⁶ with the conservation fixer. CPU review 2495500 started six seconds after eligibility and completed in 5m27s; contact-sheet job 2495680 completed in four seconds. Both 151-frame movies passed full decoding, use identical fixed scales across cases and heights, and were visually reviewed at five times. The first CPU-only setup attempts 2492589 and 2492984 are preserved: a nonrotating initializer guard and a 1.65×10⁻¹⁶ repeat-initialization difference were corrected in separate source versions before GPU launch. Original raw output and all failed sources are retained. The control movie uses a fixed K/K(0) axis from 0.99 to 1.01 so its small drift is not visually exaggerated.

The campaign cap is three GPU-hours. Numerical stability/restart checks, a smooth rotating control, and turbulent physical fidelity are separate claims. No long continuation, viscosity sweep, or acoustic-damping sweep is released by this report. Frozen failed setup attempts are retained in the source archive. Bulk fields remain on Unity in registered scratch storage, expiring December 27, 2026; the gallery contains finished media, reports, and source only.

The exact pinned source audit confirms fast-variable halo exchange within each acoustic substep, and geographic latitude in the Coriolis calculation. The frozen undamped acoustic operator's growing mode remains a separate result; the fully damped nonlinear energy exchange has not been closed here. Snapshot mass-flux budgets do not reconstruct historical fixer corrections or acoustic work. Kinetic-energy loss alone does not establish a grid-scale cascade.

[Source additions](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/sources.tar.gz) · [Machine-readable campaign state](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/evidence/campaign-state.json) · [Earlier investigation and full pinned reproduction bundle](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-grid-investigation-2026-11-30/).
