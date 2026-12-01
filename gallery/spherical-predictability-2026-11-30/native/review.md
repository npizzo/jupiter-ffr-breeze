# Native-panel audit of the spherical runs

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
