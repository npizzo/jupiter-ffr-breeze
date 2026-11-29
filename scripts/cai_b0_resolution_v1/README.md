# B0 resolution feasibility test

Authorized November29: determine whether coarse exploration is defensible before releasing rotating compressible B7. Existing production source and jobs remain untouched. All computation on Unity.

From preserved native B0 t400 checkpoint, advance to464: ~4.2 depth/vertical-RMS crossing times. Discard400–416, compare416–464. Fine512²×101; coarse256²×101 with native Cai closure; second coarse branch with Deardorff coefficient divided by sqrt(2) to preserve the fine mixing-length prefactor C² sqrt(dx dy) dz. This holds the constitutive length, not the realized viscosity, which still depends on resolved strain.

Unchanged: 3D dry compressible total energy, periodic4×4 horizontal box, height1, impermeable stress-free lids, fixed top T1, bottom flux.001, Ω0, beta0, WENO9, thermal conduction, CFL.25, no jet. Coarse states use conservative horizontal cell/dual-volume averages of all prognostic conserved fields; energy removed from resolved motion remains in total energy and changes internal energy. Record the remapping adjustment; no artificial eddies or extra forcing.

CPU preflight uses the actual driver, conservative restriction, integration, all outputs and checkpoint restart, plus postprocessor readback and transfer identities. All Julia files parsed first. Source/environment fingerprint verified again on GPU. Each GPU allocation exercises small-grid restart before production. No integration after a failed guard. Six-hour fine and three-hour coarse bounds; incomplete is HOLD.

Diagnostics: horizontal velocity/w/vorticity spectra, common-band k1–32 variance, convective median w wavenumber, vertical RMS, top and mid-layer heat flux, viscosity and performance. Offline Favre coarse-graining reports Pi+Lambda (forward positive) across horizontal Gaussian filters kc2,4. This is a continuum transfer estimate from full saved fields, not an exact solver-native budget. Test Galilean invariance, uniform-velocity zero transfer, velocity-reversal sign. Native energy checks remain.

Predeclared exploratory screen: fine cutoff tails <1% velocity,2% w,10% enstrophy; coarse <5%,5%,20%. Common-band variances, velocity RMS and median w wavenumber agree within20%; top flux within10%; mid enthalpy within20% with floor.0002. At both filter scales mean transfer must have matching sign in both half-windows, exceed half-window variability, and agree within30%. See assess.py for exact definitions. These are engineering tolerances, not literature error bars or rigorous confidence intervals. Ambiguous is HOLD. Both coarse variants must pass; disagreement exposes closure sensitivity.

A PASS is permission to review three-depth movies and release a separately validated coarse rotating B7 (fixed Ω2.56, original rest initialization). It is not proof that long-time LSV sign selection converges, nor that B0 is equilibrated. No silent bypass of the original full-resolution calibration chain.
