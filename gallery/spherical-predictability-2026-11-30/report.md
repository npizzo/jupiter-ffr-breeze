# Yin–Yang predictability tests

November 30, 2026 · Short diagnostic campaign · Prepared for scientific feedback

The rotating balanced-flow control passes through 3a/U. Native diagnostics show broad overlap disagreement and nearly mass-balanced vertical circulation. Matched turbulent twin results are pending; the coupling question remains open.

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

The matched baseline and one smooth 10⁻⁵ m/s toroidal velocity perturbation (degrees 8–12, seed 20261130) passed CPU initialization and restart checks. The GPU pair was launched after the rotating-control review, on one A100 with a 90-minute cap and target 3a/U for each member. Pressure and density are initially unchanged; the perturbation is not exactly balanced. Results will be added after review. No turbulent fidelity claim follows from the smooth control alone.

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

The rotating control passed CPU job 2492779 and nine GPU checks in 2493049. Its A16 allocation was stopped after 46m22s because measured startup plus integration would exceed the unextendable 1h reservation. CPU continuation job 2493884 restored an actual GPU checkpoint exactly and gave identical direct/restarted evolution. A100 job 2494331 continued from 1.6a/U to 3a/U in 25m33s; review 2494343 passed. Completed control usage is 71m55s of GPU wall time. Twin CPU 2493164 passed; GPU 2495464 reserves 90min, placing completed plus reserved GPU time at 2h41m55s, below the 3h campaign cap. The first CPU-only setup attempts 2492589 and 2492984 are preserved: a nonrotating initializer guard and a 1.65×10⁻¹⁶ repeat-initialization difference were corrected in separate source versions before GPU launch. Original raw output and all failed sources are retained. The control movie uses a fixed K/K(0) axis from 0.99 to 1.01 so its small drift is not visually exaggerated.

The campaign cap is three GPU-hours. Numerical stability/restart checks, a smooth rotating control, and turbulent physical fidelity are separate claims. No long continuation, viscosity sweep, or acoustic-damping sweep is released by this report. Frozen failed setup attempts are retained in the source archive. Bulk fields remain on Unity in registered scratch storage, expiring December 27, 2026; the gallery contains finished media, reports, and source only.

The exact pinned source audit confirms fast-variable halo exchange within each acoustic substep, and geographic latitude in the Coriolis calculation. The frozen undamped acoustic operator's growing mode remains a separate result; the fully damped nonlinear energy exchange has not been closed here. Snapshot mass-flux budgets do not reconstruct historical fixer corrections or acoustic work. Kinetic-energy loss alone does not establish a grid-scale cascade.

[Source additions](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/sources.tar.gz) · [Machine-readable campaign state](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-predictability-2026-11-30/evidence/campaign-state.json) · [Earlier investigation and full pinned reproduction bundle](https://npizzo.github.io/jupiter-ffr-breeze/gallery/spherical-grid-investigation-2026-11-30/).
