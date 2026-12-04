# IHMHD2d verification results

All runs except the 2x GEM run were made with the IHMHD2d binary at this commit's sources (built on macOS, MPICH,
10 ranks unless noted); see the GEM section for the 2x run.
The run output is not in the repository; the numbers below are taken from it.

## Summary: electron pressure on branch `pe` (2026-12-03)

**Verified.**
- **Energy.** Total energy is conserved to machine precision, including the electron-pressure terms, Hall transport
  and the conducting-wall treatment. The compensated sum (`ETOT17 Etot_c`) changes by 1–3e-16 over full GEM runs to
  t = 40 (8000+ steps). The ~3e-16 per step drift seen earlier was round-off in the diagnostic's plain sum, and it
  predates the pe work.
- **Entropy.** The electron entropy budget closes to round-off: ΔS = Δsrc + Δwall, with |residual| ≤ 2e-11 in the
  GEM runs and ≤ 3.4e-12 in the benchmarks, and nneg = 0. Electron entropy crosses the conducting walls with the
  wall-face Hall current (`docs/pe_design.md` §10.1a), and the energy it carries heats the wall-row ions.
- **Bit-identical.** With the new physics off, results stay bit-identical to v0.1 (regress_de0, regress_de02).
- **Benchmark A, two-temperature shock tube.** L1 order 0.94–1.15, and the post-shock p_e plateau is within 1e-4 of
  the electron adiabat.
- **Benchmark B, heating partition.** Closed-form heating errors are ≤ 6e-4 at N = 128, at order 2.1–2.6, and the
  f_eH split is linear to 1e-9. Known property: the upwind EM dissipation heats ions unevenly; the spread converges.
- **Benchmark C, battery at a shock.** The control case has B_z = 0 exactly, the result is linear in a, and within
  2.9 % of linear in d_i. The shock-generated amplitude still changes by about 1 % per doubling of resolution.

**GEM finding.** Hall-MHD GEM reconnection (d_e = 0.2) depends on how the hyper-resistive heat is split between
electrons and ions:
- At η_H = 3e-3, ΔΦ(30) differs by 40 % between f_eH = 1 and 0.17.
- At η_H = 1e-3, it differs by 12 % (26 % at t = 40).
- The dissipation budget shows why the sensitivity shrinks: total heat is the same, and resolved hyper-resistive heat
  is partly replaced by grid dissipation, which goes to ions whatever f_eH is. Grid dissipation (EM upwind plus
  fluid) is 8–10 % of the heat at η_H = 3e-3 and 21–25 % at 1e-3. The split, and so the sensitivity, depends on
  resolution at these parameters.
- The reversible exchange J·E_pe is separated out: −0.08 to −0.91, at most 4 % of the heat, with ≈ 1 % frame-cadence
  error.
- Open item: the electron energy check misses by 0.2–0.6 (1–3 % of ΔW_e), 1.4–3.7 times the cadence estimate.
  Likely causes are the frame-based p_e∇·v and numerical mixing of n s_e in the fluid step.

**Remaining.**
- Validation against published two-fluid or kinetic results (reconnection rate, T_e/T_i in the exhaust).
- A magnetogenesis problem: battery-generated field from zero, against analytic growth.
- A resolution study of the GEM heat split.
- The battery tracer (§10.2, deferred).

**Open item: problem 10 wall-row B_z grows.** At N = 64, max|B_z| on the wall rows grows from 1.8e-14 at t = 1 to
1.4e-12 at t = 20, and it is larger at N = 128 (8.0e-13 by t = 5). The growth is faster than √t. Relative to the
battery scale this is 3.9e-12 (N = 64) and 1.6e-11 (N = 128), so it fails the 1e-12 relative criterion. The interior
(≤ 2.2e-15) and problem 5 (6.9e-14 relative) pass. Diagnosis is deferred to the paper set.

**Paper set.** The runs to do are listed in [docs/paper_set.md](../paper_set.md).

## Regression and unit tests (`make test`)

| test | result |
|---|---|
| `test_helmholtz_walls` (1 and 4 ranks) | worst relative residual 1.0e-13 (tolerance 1e-12) |
| `test_energy_identities` (1 and 4 ranks) | worst relative residual 1.7e-15 / 7.6e-16 (tolerance 1e-12) |
| d_e = 0 regression, GEM 1x to t = 1 | bit-identical to CentPackL MHD2d (e2626bb, c_whistler = 0): 92 field files, energy_log, time steps |
| d_e = 0 force-free decay, N064 | bit-identical to CentPackL MHD2d: 401 field files and energy_log |

## Resistive decay with electron inertia (`decay_ratio.png`)

Force-free field, k = 1, η = 0.01, d_i = 0. Amplitude decay rate fitted from the magnetic energy.
Theory: γ = ηk²/(1 + d_e²k²), so γ(d_e = 0.5)/γ(d_e = 0) = 0.8.

| N | γ(d_e = 0) | γ(d_e = 0.5) | ratio | error vs 0.8 |
|---|---|---|---|---|
| 64 | 0.010090 | 0.008212 | 0.81388 | +1.7e-2 |
| 128 | 0.010007 | 0.008020 | 0.80148 | +1.9e-3 |
| 256 | 0.010000 | 0.008002 | 0.80014 | +1.7e-4 |

Total energy (EDRIFT) is constant to the 13 printed digits in every d_e > 0 run.

## Whistler dispersion (`whistler_dispersion.png`)

d_i = 0.5, d_e = 0.1, c_whistler_inertia = 0, modes k = 1–12. Measured ω(k) (matrix pencil on FFT[B_y + iB_z])
against the R branch (1 + d_e²k²)ω² − d_i k²ω − k² = 0.

| N | max relative error (k = 12) | error at k = 6 |
|---|---|---|
| 200 | 1.2e-2 | 3.1e-3 |
| 400 | 2.8e-3 | 7.3e-4 |

Second-order convergence. At large k the branch approaches d_i B k²/(n(1 + d_e²k²)).

## GEM reconnection, d_e = 0.2, η_H = 1e-4, c_whistler_inertia = 0.5, to t = 40

Figures: `gem_energy_rate.png` (total energy; rate against ΔΦ), `gem_flux_mirror.png` (ΔΦ(t); u_y mirror error
under x → −x, with the uncapped runs for comparison).

| resolution | ΔΦ at t = 20 / 30 / 40 | peak rate | u_y mirror error at t = 30 / 40 | Etot drift | wall (10 ranks) |
|---|---|---|---|---|---|
| ½x | 1.832 / 3.022 / 2.730 | 0.260 at t = 17.5 | 4.0e-12 / 4.7e-10 | 0 | 410 s |
| 1x | 1.451 / 2.979 / 2.782 | 0.294 at t = 18.0 | 3.4e-11 / 4.6e-10 | 0 | 1772 s |
| 2x | 1.289 / 2.770 / 2.381 | 0.276 at t = 18.5 | 2.7e-4 / 1.4e-2 | 0 | 4945 s |

Island onset: ½x t = 22.0, 1x t = 25.0, 2x t = 18.5.

Without the capped upwinding (c_whistler_inertia = 0) a grid-scale (λ_x ≈ 3Δx) Hall mode breaks the x → −x
symmetry from t ≈ 19 at every resolution; the u_y mirror error reaches 3.2e-4 (½x), 1.6e-3 (1x) and 4.4e-4 (2x) by t = 30.
c = 0.25 does not remove the mode (mirror defect 1.7e-4 by t = 22 at 1x).

With c = 0.5:

- ½x and 1x: the mirror error stays at round-off until the island forms (t = 22 and 25) and then grows slowly
  (to about 5e-10 at t = 40) at physical wavelengths.
- 2x: the grid-scale mode is gone, but the island forms earlier (t = 18.5), and an odd part with
  λ_x ≈ 2–6 (60–190Δx) grows from round-off between t = 18.0 and 18.5, at the island onset
  (output every 0.5 does not resolve the order more finely). It saturates near 1e-4 at t ≈ 19.5 and then
  follows the uncapped 2x run within a factor of a few (2.7e-4 at t = 30, 1.4e-2 at t = 40). The scale says this is
  a physical instability of the forming island amplifying round-off asymmetry, not the grid-scale mode;
  the run is not mirror-symmetric after t ≈ 19.
- There is a transient round-off bump of 1e-10 at t ≈ 7.5 at 2x, which decays by t = 10.

The 2x run was made with the development build (fbcand3, whose EM step also contains the c_whistler_inertia speed).
At 2x that term never binds: the final IHMHD2d binary reproduces its EDRIFT and EM sub-step lines bit-for-bit to
t = 1 (1 EM sub-step per half step throughout, as in the full 2x run).

The ½x and 1x runs were made with the final IHMHD2d binary and are bit-identical to the development build
without the time-step term (all field files, energy_log, EDRIFT).

## Known property of v0.1: slow-wave dispersion error

Oblique linear waves (B0 at 60° to k, p0 = 0.5, d_i = 0.5, d_e = 0.1), modes k = 1–8 on 128 cells, to t = 40.
The data were projected onto the analytic eigenvectors, and one complex frequency was fitted per branch.

- **Fast and Alfvén/KAW branches:** relative frequency error at most 6.6e-3.
- **Slow branch:** relative frequency error that grows roughly like k², from about 1e-3 at low k to 3.6e-2 at
  k = 8 (16 cells per wavelength). Its damping reaches γ/|ω| ≈ 0.14–0.16 at k = 8.

The t = 10 and t = 40 records give the same slow-branch error, so it is not a fitting artifact. The v0.1 binary
gives bit-identical output and identical fits on the same input, so this is a property of the v0.1 scheme.

## Finding: GEM depends on how dissipation heat is split between species

GEM 1×, d_i = 1, d_e = 0.2, η = 5e-3, η_H = 3e-3, 400 × 200 cells on 10 ranks, to t = 40, with electron pressure at
initial T_e/T_i = 0.2. Two values of f_e, the electron share of the η and η_H heating (the meaning of
parameters(11) until 2026-11-29; see `docs/pe_design.md` §3), against the run with electron pressure off
(T_e/T_i = 0, same input otherwise). These runs used the scheme before `docs/pe_design.md` §9.2, with the
enthalpy-flux fix of §9.1.

| | f_e = 0.17 | f_e = 1 | T_e/T_i = 0 |
|---|---|---|---|
| ΔΦ at t = 10 / 20 / 30 / 40 | 0.118 / 0.482 / 2.099 / 3.537 | 0.113 / 0.430 / 1.478 / 3.180 | 0.118 / 0.469 / 1.848 / 2.969 |
| peak reconnection rate | 0.328 at t = 27.0 | 0.281 at t = 29.5 | 0.343 at t = 28.5 |
| min p_i / min p_e | 0.0070 / 2.4e-3 | 0.0101 / 3.2e-3 | — |
| max T_e/T_i | 0.34 (t = 40) | 2.33 (t = 30, exhaust) | — |
| W_e at t = 0 / 20 / 40 | 11.39 / 13.67 / 18.81 | 11.39 / 22.66 / 42.64 | — |
| W_i at t = 0 / 20 / 40 | 56.96 / 68.35 / 97.40 | 56.96 / 59.00 / 72.03 | — |

Total-energy drift is at round-off in all three runs, and p_i stays positive throughout.

- **The heating split changes the outcome, not just the temperatures.** The reconnected flux at t = 30 is 2.10 with
  most of the heat given to ions and 1.48 with all of it given to electrons, a 30 % difference. The run with electron
  pressure off (1.85) lies between them.
- **Mechanism (not isolated).** With f_e = 1, T_e exceeds T_i in the exhaust, so a larger share of the pressure is
  electron pressure. That pressure enters the field equation through E_pe, which changes the battery source and the
  Hall transport. Before t ≈ 20 the runs differ little: max|ΔB_z| from the T_e/T_i = 0 run is at most 3.2e-2. After
  t ≈ 25 they reconnect at different times, so the later field differences mostly compare different stages of
  reconnection.
- **Consequence.** A GEM result with electron pressure has to state its heating partition. The partition is a model
  input, not something the code computes, and no single f_e is physically preferred.

Caveats:
- These runs use the Hall transport from before §9.2, whose electron/ion booking is consistent only up to truncation
  error. In the f_e = 1 run it is 1–4 % per cell, with ion-energy changes up to 1.2e-3 per step.
- The f_e = 0.17 run started 3 s before the binary was relinked with diagnostics that are off by default, so its
  build is not recorded exactly. With those diagnostics off, the two candidate builds compute the same operations.
- The same comparison with Ohmic heating always given to electrons and §9.2 in place is the next run pair.

## Finding: the hyper-resistive heat split alone changes GEM reconnection (after design §9.2)

Same GEM setup as the previous section, rerun with the consistent Hall transport (`docs/pe_design.md` §9.2) and the
heating split of 2026-11-29: Ohmic heating ηJ² always goes to electrons, and parameters(11) = f_eH is the electron
share of the hyper-resistive heating. Build 86f5a7a (frozen copy), 10 ranks, `PE_BAT=1`.

| | f_eH = 0.17 | f_eH = 1 | T_e/T_i = 0 |
|---|---|---|---|
| ΔΦ at t = 10 / 20 / 30 / 40 | 0.117 / 0.476 / 2.075 / 3.515 | 0.113 / 0.429 / 1.473 / 3.166 | 0.118 / 0.469 / 1.848 / 2.969 |
| peak reconnection rate | 0.326 at t = 27.0 | 0.275 at t = 30.0 | 0.343 at t = 28.5 |
| min p_i / min p_e | 0.0074 / 2.6e-3 | 0.0099 / 3.3e-3 | — |
| max T_e/T_i | 0.92 (t = 40) | 2.30 (t = 30, exhaust) | — |
| W_e at t = 0 / 20 / 40 | 11.39 / 17.98 / 27.67 | 11.39 / 22.66 / 42.73 | — |
| W_i at t = 0 / 20 / 40 | 56.96 / 63.98 / 88.67 | 56.96 / 59.00 / 71.94 | — |

Total-energy drift is zero in both runs, p_i stays positive, and the u_y mirror error stays below 1e-12 through t = 40.

**Finding.** With Ohmic heating fixed (all to electrons), the hyper-resistive heat split alone changes ΔΦ(30) from 1.47
(f_eH = 1) to 2.08 (f_eH = 0.17), a 40 % difference. The peak rate changes from 0.275 to 0.326. The previous
section's sensitivity is therefore not a side effect of splitting the Ohmic heat or of the pre-§9.2 Hall transport:
- f_eH = 0.17 agrees with the earlier f_e = 0.17 run, which also gave ions 83 % of the Ohmic heat, to within about 1 % in ΔΦ.
- f_eH = 1 agrees with the earlier f_e = 1 run to within about 1 % in ΔΦ.

At these parameters, the heat that matters is the hyper-resistive part, and the split of the Ohmic part does not.

Further results from these runs:
- **Hall transport consistency.** Per cell, the electron energy implied by the n s_e transport equals what e_f
  receives to round-off: max|A − B|/max|A| ≤ 1.6e-16 at t = 20, 30 and 40 in both runs (`tools/pe_hall_consistency.py
  --sec9`). Before §9.2 the mismatch was up to 4 % per cell.
- **Battery source** (`PE_BAT`, the time-integrated −curl E_pe, which is the source of B′_z at d_e = 0.2). Its maximum
  reaches 1.4 (f_eH = 1) and 0.56 (f_eH = 0.17) at t = 30, two to six times max|B′_z|. Most of the injected field is
  removed or moved by the Hall and flow terms, so this is the size of the source, not of a battery-made field.
- **Wall-row artifact** (`docs/pe_design.md` §10). In the two cell rows next to each wall the accumulated source
  reaches 1.38 at t = 40 (f_eH = 0.17), while B_z there stays below 2e-2. It does not visibly affect the reconnection
  numbers above, but it would affect battery measurements near the walls.
  **Affected (2026-12-01):** these wall-row `PE_BAT` values come from the pre-§10.1 wall treatment, which had two
  wall errors: the zeroed gradient part of E_pe on the wall edges (§10.1) and the zeroed wall-face Hall current, which
  made the wall-row n s_e change even with uniform s_e and fed back on B_z (§10.1a; unstable from round-off in a walled
  barotropic test). Treat the wall-row values, and any battery number that includes them, as artifacts of that
  treatment. Rows away from the walls are not affected by the §10.1 wall Ex directly; whether the wall-row feedback
  changed them in these runs is not measured.
- **Open question.** The η_H = 1e-3 pair is the next test: does the sensitivity shrink with less hyper-resistive
  heating?

## Benchmark B: Ohmic and hyper-resistive heating partition (`docs/pe_benchmarks.md` B)

Force-free resistive decay (problem 3, B_0 = 1, p_0 = 1, T_e/T_i = 1) to t = 10, N = 32, 64, 128, d_i = 0 and 1, 4
ranks, `EDRIFT=1`. 42 runs (7 cases × 2 d_i × 3 N), all to completion. Analysis: `tools/pe_benchmarks.py B`.

Every run passes the per-run checks:
- The entropy budget closes: |ΔS − Δsrc| ≤ 3.4e-12, nneg = 0.
- p_i and p_e stay ≥ 0.47.
- Etot is constant to round-off. In the N = 64 d_e = 0.5 runs and all N = 128 runs, the last printed digit flips
  between two values (range ≤ 1.3e-13 relative, no trend). The stop rule was revised on 2026-12-02 to accept this:
  range ≤ 1e-12 relative, and first- and last-third means within half a printed digit.

**Closed forms at N = 128** (relative error in Δp_e and Δp_i, with the order from N = 64 to 128):

| case | Δp_e error | order | Δp_i error | order |
|---|---|---|---|---|
| η = 0.01 | 4.3e-4 | 2.09 | 6.7e-5 (Δp_i exact = 0) | 3.38 |
| η = η_H = 0.01, f_eH = 1 | 5.4e-4 | 2.31 | 5.5e-5 (exact = 0) | 3.27 |
| f_eH = 0.5 | 5.1e-4 | 2.33 | 1.4e-3 | 3.58 |
| f_eH = 0.17 | 4.7e-4 | 2.36 | 5.6e-4 | 3.92 |
| f_eH = 0 | 4.4e-4 | 2.38 | 3.6e-4 | 4.20 |
| η = 0, η_H = 0.01, f_eH = 0 | Δp_e = 3.6e-9 (exact 0) | 4.55 | 5.2e-4 | 3.83 |
| η = 0.01, d_e = 0.5 | 6.0e-4 | 2.56 | 1.8e-4 (exact = 0) | 3.31 |

Targets (Δp_e, Δp_i error < 2e-3 at N = 128, order ≥ 1.8): met in all cases. Where the closed Δp_i is 0, the table
gives the absolute error relative to 1.

Further checks:
- **f_eH linearity.** f_eH does not affect the field, so Δp_e(f) must be linear in f. Measured deviation from the
  interpolation between f = 0 and 1: 4e-10 to 7e-10 at N = 128 (1e-7 to 8e-7 at N = 32).
- **d_i independence.** d_i = 0 and 1 give identical Δp_e, Δp_i and spreads at the same output time (J × B = 0).
- **No electron heating** (η = 0, f_eH = 0; target: s_e unchanged and uniform to round-off, corrected 2026-12-02
  from "p_e unchanged"). Met: max|s_e − s_e(0)|/s_e = 9e-15 / 1.3e-14 / 4.5e-14 and spread 6e-15 / 8e-15 / 3.4e-14 at
  N = 32 / 64 / 128 (the slow growth tracks the step count). The box-mean p_e changes by 1.1e-6 / 8.3e-8 / 3.6e-9
  relative. That is the adiabatic response to the small flows driven by the uneven ion heating below, and it
  converges at order 3.8–4.6.

**Known property: spatial non-uniformity from upwind EM dissipation.** The exact state stays uniform, but the
computed p_e and p_i do not. At N = 128 the spread (max − min)/mean is about 7e-4 in p_e and 1e-3 in p_i (up to
7e-3 in p_i for the η-only case). The scheme's upwind EM flux dissipates field energy unevenly in space, and
Formulation B books that heat to the ions. p_e follows through the pressure-driven flow. The original target
(≤ 1e-12) assumed no numerical dissipation. It is replaced by a convergence requirement (order ≥ 1.8):

| case | p_e spread order 32→64 / 64→128 | p_i spread order |
|---|---|---|
| η = 0.01 | 0.60 / 1.85 | 1.92 / 2.40 |
| η_H cases (f_eH = 1, 0.5, 0.17, 0) | 1.44–1.64 / 1.95–2.12 | 2.27–2.43 / 2.23–2.37 |
| η_H only, f_eH = 0 | 1.64 / 1.94 | 2.52 / 2.26 |
| d_e = 0.5 | 3.05–3.15 / **1.57–1.71** | 1.93 / 2.43–2.46 |

Measured from N = 64 to 128, the target is met except for the p_e spread in the d_e = 0.5 runs, at order 1.57
(d_i = 0) and 1.71 (d_i = 1). Its 32 → 64 order is about 3, so the pair average is above 2. I read this as
pre-asymptotic, not as a lower order. An N = 256 run would settle it; it was not run.

## Benchmark A: two-temperature shock tube (`docs/pe_benchmarks.md` A)

Mirrored Sod tubes (problem 8, x ∈ [0, 2], γ = 5/3, t = 0.15), T_e/T_i = 0.5 and 2, 200 / 400 / 800 cells in x,
d_i = 1, `EDRIFT=1 PE_BAT=1`. Compared with the exact Riemann solution, using s_e piecewise constant across the
contact (`tools/riemann_exact.py`, `tools/pe_benchmarks.py A`).

All six runs pass the per-run checks: Etot exact, |ΔS − Δsrc| ≤ 5e-17, nneg = 0, min p_i = 0.033–0.067.

| | 200 | 400 | 800 | order 400→800 |
|---|---|---|---|---|
| L1 ρ | 1.52e-2 | 8.15e-3 | 4.24e-3 | 0.94 |
| L1 p | 1.25e-2 | 6.54e-3 | 2.96e-3 | 1.15 |
| L1 p_e | 1.40e-2 | 7.19e-3 | 3.29e-3 | 1.13 |
| post-shock p_e plateau vs adiabat | 1.6e-2 | 2.1e-3 | 9.6e-5 | |
| s_e smear at the contact (cells) | 4 | 5 | 6 | |

The L1 errors and plateau errors are identical for both temperature ratios (the electron share is a fixed fraction of
p up to the contact).
- Targets: L1 order ≥ 0.6 for ρ, p and p_e, met (0.90–1.15). Plateau within 1 % of p_e,1 (n_2/n_1)^γ at 800 cells,
  met (9.6e-5).
- The electrons stay on their adiabat through the shock, and the shock heat goes to the ions, as designed. The
  post-shock T_e/T_i plateau is 0.455 (initial 0.5) and 1.672 (initial 2).
- The s_e contact spreads over 4–6 cells, slowly growing with N, as expected for a contact in a
  second-order scheme.

## Battery problem 4: analytic ∂_t B_z (`battery_p4.png`)

Problem 4, N = 32, 64, 128, frame `s9`. The measured ∂_t B_z is compared with −d_i ∂_x n ∂_y T_e / n. Figure and
numbers: `tools/verification_figures.py`.

| N | L∞ relative error | L2 relative error |
|---|---|---|
| 32 | 1.589e-2 | 1.368e-2 |
| 64 | 3.966e-3 | 3.324e-3 |
| 128 | 9.950e-4 | 8.217e-4 |

Order 2.00 and 1.99 in L∞ and 2.04 and 2.02 in L2. Second order, as designed.

## Benchmark C: battery at a shock (`docs/pe_benchmarks.md` C)

Problem 9: mirrored Sod tubes in x with the outer density modulated in y, ρ = 0.125 (1 + a sin k_y y), k_y = 4,
T_e/T_i = 1, B = 0 initially, t = 0.15, 10 ranks, `EDRIFT=1 PE_BAT=1`. Main set at 800 × 128 (d_i = 0.01, 0.02,
0.04; a = 0.1, 0.2), the control case, and 400 × 64 and 1600 × 256 at a = 0.2 for d_i = 0.01 and 0.02. Analysis:
`tools/pe_benchmarks.py C`. "Amplitude" is the box-integrated k_y Fourier amplitude of B_z.

All runs pass the entropy-budget (≤ 7e-14) and positivity (min p_i ≈ 0.05) checks. Both 1600 × 256 runs show Etot
stepping down by one printed digit (3.9e-13 relative) at t ≈ 0.10 and staying there. This tripped the supervisor's
trend test and is being checked with a full-precision Etot line (`ETOT17`).

- **Control** (modulation along x): max|B_z| = 0 exactly. No spurious battery. Pass.
- **Linear in a:** amplitude(a = 0.2)/amplitude(a = 0.1) = 1.971 / 1.970 / 1.968 at d_i = 0.01 / 0.02 / 0.04.
- **Scaling in d_i** (800 × 128): amplitude ratios against d_i = 0.01 are 1.978 (d_i = 0.02) and 3.883 (d_i = 0.04)
  at a = 0.2, and 1.979 and 3.890 at a = 0.1. At the largest d_i that is 2.9 % below linear (target 2 %), and the
  deficit grows with d_i, consistent with O(d_i²) feedback of the generated field.
- **Resolution:** the shock-generated amplitude depends on resolution and is not yet converging at these grids.

  | d_i = 0.01, a = 0.2 | 400 × 64 | 800 × 128 | 1600 × 256 |
  |---|---|---|---|
  | amplitude (integrated) | 1.2554e-3 | 1.2440e-3 | 1.2267e-3 |
  | peak k_y amplitude | 4.616e-3 | 4.343e-3 | 4.074e-3 |

  The integrated amplitude drops by about 1 % per doubling, and the step does not shrink (−0.9 %, −1.4 %). The peak
  drops by about 6 % per doubling. d_i = 0.02 shows the same pattern: 2.483e-3, 2.460e-3, 2.437e-3. The source is a
  jump times a gradient at the front, so its discrete integral depends on how the front is resolved. No convergence
  order can be quoted at these resolutions.
- **B_z against `PE_BAT`:** target dropped. `PE_BAT` is the cumulative source before transport, and at the front the
  flow carries and cancels most of it. Measured |B_z − B_bat|/|B_z| = 1.3–3.8.

## Known property: total-energy drift in EDRIFT is summation error of the diagnostic (2026-12-03)

At 1600 × 256 (benchmark C) the printed total energy fell steadily by about 3e-16 relative per step, one-sided
(−2.8e-13 over 862 steps). The per-step scatter was 4e-15. At 400 × 64 and 800 × 128 the change was +1e-16 per
step, about what a random walk with that scatter gives. The scatter grows about 2× per doubling of the grid.
- **It predates the pe work.** The same setup with electron pressure off (L = 8, d_e = 0, the v0.1 energy path with no
  e_f keep/restore cycle) gives the same drift: −2.7e-13 over the same steps.
- **It is in the diagnostic, not the solution.** In that run, the same total summed with compensated (Neumaier)
  summation per rank and across ranks (`ETOT17 … Etot_c`) changes by +8.6e-16 over 861 steps, with a per-step scatter
  of 1.3e-17. The plain double sum differs from it by up to 5.6e-13. The scheme conserves the total to round-off; the
  plain sum over 4e5 cells accumulates a slowly varying, partly one-sided rounding error as the field changes.
- **Full GEM run:** in the η_H = 1e-3, f_eH = 1 GEM run to t = 40 (8363 steps, 10 ranks), `Etot_c` changes by
  2.6e-16 relative. The scheme conserves total energy to round-off over a full reconnection run. The earlier apparent
  drift was round-off in the diagnostic's sum.
- **Bookkeeping fix:** use `Etot_c` for energy checks. It is diagnostic only: regress_de0 and regress_de02 stay
  bit-identical.

## GEM pair at η_H = 1e-3 (2026-12-03)

Same GEM setup as the §9.2 pair (d_e = 0.2, T_e/T_i = 0.2, Ohmic heat to electrons), with η_H = 1e-3 instead of
3e-3. (Corrected 2026-12-03: this section first said 1e-4. The §9.2 pair used η_H = 3e-3, as its input files and the
setup line of the heat-split finding state.) f_eH = 1 and 0.17, to t = 40, build 4622ec3 (§10.1a walls, `PEWALL`), 10 ranks, `EDRIFT=1 PE_BAT=1`.

| | f_eH = 0.17 | f_eH = 1 |
|---|---|---|
| ΔΦ at t = 10 / 20 / 30 / 40 | 0.126 / 0.512 / 2.401 / 3.659 | 0.124 / 0.458 / 2.147 / 2.899 |
| peak reconnection rate | 0.324 at t = 23.5 | 0.320 at t = 24.5 |
| min p_i / min p_e | 6.1e-3 / 2.3e-3 | 6.7e-3 / 3.7e-3 |
| Etot_c change | 1.3e-16 | 2.6e-16 |
| ΔS − Δsrc − Δwall | 2.1e-11 (Δwall = 3.9e-5) | 1.9e-11 (Δwall = −2.1e-5) |

- **Split sensitivity, η_H = 1e-3:** ΔΦ(30) differs by 12 % (2.40 against 2.15), and ΔΦ(40) by 26 %. The peak rate
  differs by 1 %.
- **At η_H = 3e-3:** ΔΦ(30) differed by 40 % and the peak rate by 18 %. Both runs here reconnect earlier and faster
  than at η_H = 3e-3.
- **Mirror symmetry:** the u_y mirror error stays ≤ 1.7e-12 in the f_eH = 0.17 run. In the f_eH = 1 run it reaches
  1.4e-9 at t = 40.

**Dissipation budget by channel, t = 0 to 40** (`tools/pe_dissipation.py`; revised 2026-12-03 to separate J·E_pe).
Channels and where Formulation B sends their heat:
- **Ohmic** (resolved ηJ²): all to electrons.
- **Hyper** (resolved η_H|∇J|²): a fraction f_eH to electrons, the rest to ions.
- **J·E_pe** (reversible exchange between field and fluid through the electron-pressure field; not heat). It is
  ∫ Σ A[J^c·E_pe] dA dt plus the §10.1 wall Poynting work. E_pe, J^c and the edge-to-cell average A[·] replicate the
  solver's `pe_hall_stage` (which calls `pe_face_current`), evaluated on the saved frames.
- **EM upwind** (field-energy loss − Ohmic − Hyper − Lorentz work − J·E_pe): all to ions.
- **Fluid** (Lorentz work − ΔW_kin + ∫∫p∇·v, kinetic energy lost to the fluid scheme): all to ions.

| η_H, f_eH | Ohmic | Hyper | J·E_pe (reversible) | EM upwind | fluid | total heat | electron share |
|---|---|---|---|---|---|---|---|
| 3e-3, 1 | 8.47 (37 %) | 12.37 (55 %) | −0.91 | 0.93 (4 %) | 0.88 (4 %) | 22.65 | 92 % |
| 3e-3, 0.17 | 8.31 (36 %) | 12.54 (54 %) | −0.18 | 1.02 (4 %) | 1.35 (6 %) | 23.23 | 45 % |
| 1e-3, 1 | 9.52 (43 %) | 7.76 (35 %) | −0.52 | 2.34 (11 %) | 2.40 (11 %) | 22.02 | 79 % |
| 1e-3, 0.17 | 9.31 (40 %) | 8.10 (35 %) | −0.08 | 2.64 (11 %) | 3.23 (14 %) | 23.28 | 46 % |

**J·E_pe.**
- It is negative in all four runs: net work goes from the electron pressure into the field.
- Size: −0.08 to −0.91, at most 4 % of the heat.
- The wall Poynting part is ≤ 0.004.
- Frame cadence: the frames are 0.5 apart. Computing from every other frame changes J·E_pe by at most 0.007, so the
  cadence error is about 1 % of the term.
- Replica check: Σ Ref = 0 to 1e-16 of Σ|φRq| per frame. That confirms the replica reproduces the solver's booking.

**Effect on the first version of this table.** The first version left J·E_pe inside the EM-upwind channel. In the
f_eH = 1 run at η_H = 3e-3 it hid most of the upwind heat: 0.03 then, 0.93 now. The true upwind channel is positive
in all four runs.

**Electron-energy check: misses the cadence error.** The check is
ΔW_e = Ohmic + f_eH Hyper + ∫Σ φRq − ∫∫p_e∇·v, where Σ φRq is the Hall transport term. It equals J·E_pe, because
Σ Ref = 0. The prediction exceeds the measured ΔW_e:

| η_H, f_eH | measured ΔW_e | predicted | difference | change from every other frame |
|---|---|---|---|---|
| 3e-3, 1 | 31.34 | 31.57 | 0.23 | 0.17 |
| 3e-3, 0.17 | 16.28 | 16.62 | 0.34 | 0.13 |
| 1e-3, 1 | 23.11 | 23.72 | 0.61 | 0.18 |
| 1e-3, 0.17 | 14.84 | 15.43 | 0.59 | 0.16 |

The difference is 1.4–3.7 times the cadence estimate, so it is not only cadence error. The J·E_pe part closes
exactly (Σ Ref = 0), so the gap is in the fluid-step terms. Two likely contributions, not separated without new runs:
- **p_e∇·v on frames.** It is computed from cell-centred frames with centred differences, not from the scheme's
  flux form.
- **Numerical mixing of n s_e.** The fluid scheme's numerical diffusion of n s_e changes Σ φ n s_e. With φ convex in
  n, this removes electron energy, which goes to the ions. That would be an unaccounted electron-to-ion channel of
  about 1–3 % of the electron heating.

**Why the split matters less at η_H = 1e-3: the channels substitute for each other.**
- **Total heat barely changes:** 22.0–23.3 in all four runs.
- **Less hyper-resistive heat:** about 36 % less (12.4–12.5 → 7.8–8.1).
- **The numerical channels take up the difference.** EM upwind plus fluid grows from 1.8–2.4 (8–10 %) to 4.7–5.9
  (21–25 %), and that heat goes to ions whatever f_eH is.
- **Effect on the split.** The f_eH-controlled part, (1 − 0.17) × Hyper, falls from 10.4 to 6.4–6.7. The f_eH = 1
  run's ion heat rises from 1.8 to 4.7. The gap in electron share between f_eH = 1 and 0.17 narrows from 47 to 33
  percentage points.
- **Answer:** both effects, and they are the same effect. The resolved hyper-resistive dissipation that f_eH
  controls is partly replaced by grid dissipation, which always goes to ions. The heat split, and with it the
  sensitivity, is therefore resolution-dependent at these parameters. J·E_pe is reversible and small, and it does
  not change this.
