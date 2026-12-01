# Marcus corrected-state performance validation — November 30, 2026

GPU job 2487627 completed at 6:39 p.m. Eastern on November 30, after 28 min 09 s on an NVIDIA H100 80GB. CPU review 2499131 completed the saved-time comparisons and media checks. No Marcus simulation is running; old day-40 job 2410276 remains held. No longer continuation is released.

All cases continued the same corrected checkpoint from t=1800 to 3600 seconds at 768×768×256, with unchanged physics/reference atmosphere. Maximum timesteps were 4, 8 and 16 seconds, with buoyancy-step factors 0.1, 0.2 and 0.4 and CFL 0.25. Each passed full-volume endpoint comparisons and exact serialized-restart agreement. Saved-plane checks are recorded separately below.

| Maximum timestep | Saved-series result | Warmed wall s/model s | Conditional 12-day GPU hours | Maximum vorticity relative L2 |
|---|---|---|---|---|
| 4 s | PASS_SHORT_TEST | 0.19682 | 56.7 | 0 |
| 8 s | PASS_SHORT_TEST | 0.08767 | 25.2 | 2.84977e-06 |
| 16 s | FAIL_ACCURACY_SCREEN | 0.07418 | 21.4 | 1.58164e-05 |

The 8-second case is the fastest option that passed every short-test screen. The 16-second case failed the saved-plane vertical-velocity RMS criterion at the deepest plotted level from t=2880 to 3600 seconds; its maximum relative error was about 1.158%, exceeding the 1% criterion. Its maximum absolute pointwise error remained below 0.005 m/s. A full-volume endpoint norm had hidden this localized relative discrepancy. The 16-second estimate is not an eligible production estimate.

Timing is weighted over blocks beginning at least 40 nominal timesteps after branch start, including diagnostic/output/checkpoint events in those blocks, excluding construction, endpoint comparisons and repeat restart branches. These are short-interval extrapolations, not runtime guarantees: the later CFL, stability and I/O costs can change. Queue and startup are additional. The earlier 192-hour estimate for 12 days used an A100 and the older diagnostics; its ratio to these H100 timings does not isolate the algorithmic speedup.

## Review repair

The first CPU reviewer (2487772) failed its file-count assertion: each branch saved the required 16 physical times plus an extra first-step callback frame at 1800+dt. Review v5 preserves the original failed review and raw output, requires all 16 common times exactly, validates the expected extra frame and its finite fields, and compares fields only at identical physical times. No GPU rerun or physics change was needed. Extra frames are recorded in report.json and are not interpolated into comparisons.

## Movies and scientific limits

Each movie shows three actual heights (-40.557, +7.783, +50.264 km relative to 1 bar), vorticity above absolute tracer. The common 16 snapshots span 30–60 simulated minutes at two-minute cadence; each is shown for one video second. All movies share fixed color scales and crop. Vorticity uses symmetric asinh width 0.1; tracer uses asinh centered at 0.5, width 0.01, range 0–1. No per-frame normalization or fabricated intermediate fields. All movies passed full decoder validation on Unity.

This is a nearby statically stable reconstruction, not the authors' exact atmosphere. The mismatch with the published N² profile remains unresolved. One hour of evolution cannot establish 12- or 40-day coherent-vortex survival, spatial convergence, or long-term accuracy of the larger timesteps. The old day-40 checkpoint belongs to the superseded initial conditions and must not be used as a continuation of the corrected state.

Simulation source: marcus_cv1_performance_v4. CPU preflight: 2486431. Reference SHA256: a1e3c75967dcee06a4a1c3edc4eb9902a1ad7c42276d827186027186a0d8efb5. Total GPU use for this bounded campaign: 2158 seconds (469 seconds failed earlier attempt plus 1689 seconds completed validation), below the 3-hour cap. Scientific analysis, rendering and decoder checks ran on Unity. Raw output remains in the registered scratch workspace, expiry December 27, 2026 at 14:24:16 UTC. Finished media and derived reports are published here; raw fields are not.
