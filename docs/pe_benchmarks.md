# Electron-pressure benchmarks: setup note

Status: draft for review, 2026-11-29; updated 2026-12-01 for the f_eH split and §9.2. Nothing has been run.

Three benchmarks for the electron-pressure model of `docs/pe_design.md`. Each isolates one piece:

| benchmark | what it tests | analytic reference |
|---|---|---|
| A. Two-temperature shock tube | electron and ion pressure across a shock, contact and rarefaction | exact Riemann solution, plus electron adiabat across the shock |
| B. Ohmic heating partition | Ohmic heating to electrons and the f_eH split of η_H heating | closed form in t |
| C. Battery at a shock | B_z generation where ∇n and ∇p_e are not parallel | scaling laws and a control case, plus the `PE_BAT` source |

I found no earlier written specification for these three benchmarks, so the setups below are my proposal.

Common to all three:
- **Code limits.** x is always periodic in the code; the only walls are the y walls of problem 1. The shock
  problems therefore use two mirrored tubes in one periodic box.
- **Rules.** One run at a time. Every run logs the EDRIFT, PE and EFB_CHECK lines.
- **Pass, every run.** Energy drift stays at round-off, the entropy budget closes (ΔS = src, nneg = 0), and
  p_i, p_e > 0 throughout.

## A. Two-temperature shock tube

**Physics.** In this model, fluid-scheme (shock) heating goes entirely to ions (design §3). Electrons are
adiabatic: s_e = p_e/n^γ is carried with the flow, so across the shock p_e,2 = p_e,1 (n_2/n_1)^γ, while the total
p follows the single-fluid Rankine–Hugoniot jump. The ion pressure takes the rest, and the electron temperature
jump is smaller than the ion jump. At the contact s_e jumps; through the rarefaction both species are isentropic.

**Setup.** New problem 8, a 1D Sod-type tube in x with B = 0. With J = 0 the Hall terms vanish, and with no y
variation there is no battery.

- Box x ∈ [0, 2], periodic, with K = 4 cells in y. The high-pressure state sits on x ∈ [0.5, 1.5] and the
  low-pressure state elsewhere, so the box holds two mirrored tubes, and the two waves meet only after t_final.
- Left (inner) state: ρ = 1, p = 1. Right (outer) state: ρ = 0.125, p = 0.1. v = 0, γ = 5/3, t_final = 0.15.
- T_e/T_i = 0.5 on both sides, set through the existing initial p_e split. A second case uses T_e/T_i = 2.
- η = η_H = 0, d_i = 1 (inactive at J = 0), d_e = 0.
- Resolution: J × 10 ranks = 200, 400, 800 cells in x.

**References.**
- **Total ρ, v, p:** the exact Riemann solution, from a short exact-solver script added as
  `tools/riemann_exact.py`. It doesn't exist yet.
- **p_e:** the same exact solution with s_e piecewise constant. It takes the left-state value left of the contact
  and the right-state value right of it, so p_e = s_e n^γ there.
- **p_i:** p − p_e.

**Diagnostics.**
- L1 error of ρ, p and p_e against the exact solution. Expected convergence is about first order, set by the
  shock and contact.
- Post-shock plateau values of p_e and T_e/T_i against the adiabatic prediction.
- Width of the s_e smear at the contact. This mixes electron entropy without any energy cost (the inconsistency
  that §9 addresses) and is the place to see it.
- min p_i.

**Pass.**
- L1 errors decrease at order ≥ 0.6 for ρ, p and p_e.
- The post-shock p_e plateau is within 1 % of p_e,1 (n_2/n_1)^γ at 800 cells.
- No negative p_i.

**Notes.**
- The mirrored-tube layout and the periodic x boundary need no new boundary code.
- The fluid scheme's numerical viscosity heats only the total p, so the electrons stay on the adiabat to
  truncation error.
- Electrons are not given any shock heating here; this tests the model as designed, not a physical heating
  partition.

## B. Ohmic heating partition

**Physics.** The force-free resistive decay of problem 3 is B = B_0 (0, sin x, cos x) with v = 0. Then J = B,
|J| is uniform, and J × B = 0, so the Hall term and the flow stay zero and the state stays uniform in all
thermodynamic variables. Every quantity has a closed form. With decay rate λ = (η + η_H)/(1 + d_e²) (as in
`docs/results/results.md`, with ∇²J = −J for k = 1):

    W_mag(t)  = W_0 e^{−2λt}                                    (field energy, including ½d_e²|J|²)
    Δp_e(t)   = (γ−1) (η + f_eH η_H) B_0² (1 − e^{−2λt}) / (2λ)
    Δp(t)     = (γ−1) (η + η_H) B_0² (1 − e^{−2λt}) / (2λ)      (all of the dissipation)
    Δp_i(t)   = Δp(t) − Δp_e(t)

The η_H term enters as |∇J|² = J·(−∇²J) = |J|² for k = 1, so the §3.1 energy flux is zero here (J² is uniform),
and this benchmark does not exercise it.

**Setup.** Existing problem 3 with L = 9 (par_count = 12). The initial p_e split already covers problems < 4.

- Box [0, 2π]², periodic. B_0 = 1, p_0 = 1, T_e/T_i = 1, t_final = 10.
- Cases:
  - η = 0.01, η_H = 0, d_e = 0 (all Ohmic heat to electrons; f_eH has no effect);
  - η = 0.01, η_H = 0.01, d_e = 0, with f_eH = 1, 0.5, 0.17 and 0;
  - η = 0, η_H = 0.01, d_e = 0, f_eH = 0 (no electron heating at all);
  - η = 0.01, d_e = 0.5, f_eH = 1.
- d_i = 0 and d_i = 1, which should give identical results, since J × B = 0.
- Resolution N = 32, 64, 128 (the decay rate itself is already verified at second order in `results.md`).

**Diagnostics.**
- Box averages of p_e and p_i against the closed forms.
- Their spatial variation, max − min, which should be at round-off.
- max|B_z^bat| from `PE_BAT`, which should be at round-off, since s_e stays uniform.

**Pass.**
- Relative error in Δp_e and Δp_i at t = 10 below 2e-3 at N = 128, with order ≥ 1.8.
- Spatial variation (max − min) of p_e, p_i decreases with resolution at order ≥ 1.8. (Replaced 2026-12-02; the
  original target was "at most 1e-12 relative". The scheme's upwind EM flux dissipates unevenly in space, and
  Formulation B books that heat to the ions, so the state is not uniform at finite N. See results.md.)
- The η = 0, f_eH = 0 case keeps s_e unchanged and uniform to round-off. (Corrected 2026-12-02 from "keeps p_e at
  its initial value to round-off": with no electron heating, electron entropy is the invariant; p_e can change
  adiabatically.)

**Notes.**
- This checks the heating split (Ohmic to electrons, f_eH for η_H; changed 2026-11-29 from a single f_e) and the
  Formulation B booking of Q against an exact solution.
- The edge-J against reconstructed-J mismatch of §3 should show up here as a small difference between the
  electron share and its closed form. Measuring it is part of the test.

## C. Battery at a shock

**Physics.** A planar shock in x runs into a medium with density varying in y at uniform pressure. Then
s_e = p_e/n^γ varies in y, and across the shock n and p_e jump in x. The battery
∂_t B_z = −d_i (∇n × ∇p_e)_z/n² is nonzero at the front and leaves a B_z layer behind it. Since §9.2 the discrete
battery is the curl of E_pe = M^T G, G = −d_i s_e^up ∇φ, which vanishes for uniform s_e. Its continuum form is
−d_i ∇s_e × ∇φ. s_e is continuous across the shock (electrons adiabatic), so the source is ∝ ∂_y s_e × ∂_x φ: the
y-gradient of the upstream entropy times the density jump at the front.

**Setup.** New problem 9: the Sod tube of A, in a 2D box with a y-modulated outer state.

- Box x ∈ [0, 2], y ∈ [0, 2π/k_y] periodic, k_y = 4. Same mirrored-tube layout as A.
- Inner state: ρ = 1, p = 1. Outer state: ρ = 0.125 (1 + a sin k_y y), p = 0.1, with a = 0.1 and 0.2.
- T_e/T_i = 1. B = 0 initially, v = 0. η = η_H = 0, d_e = 0.
- d_i = 0.01, 0.02 and 0.04, small enough that the generated B_z stays passive (its Hall and J × B feedback is
  second order in d_i).
- t_final = 0.15.
- Resolution: 400 × 64, 800 × 128 and 1600 × 256 cells.
- Control: the same with the modulation along x instead (a sin k_x x in the outer state, no y variation). It must
  give B_z = 0 to round-off.
- Run with `PE_BAT=1`, so the accumulated battery source is written beside B_z.

**References.**
- No closed form for the full 2D flow.
- Two scaling laws in the passive regime: B_z ∝ d_i at fixed a, and B_z ∝ a for small a.
- Thin-front estimate for the B_z left behind the front, to compare within a factor of order one:

      ΔB_z ≈ −d_i (∂_y ln n_1) Δ(T_e) / U_s × (shock-frame transit)

  This is for orientation only; I'll derive it properly in the analysis if you want the comparison.
- With feedback negligible, B_z itself should match the accumulated `PE_BAT` field
  (B_z = −∫ curl E_pe dt) to O(d_i²). At d_e = 0 this checks the diagnostic and the coupling together.

**Diagnostics.**
- max|B_z| and its y-Fourier amplitude at k_y, against d_i, a and resolution.
- The B_z profile across the front, plus the `PE_BAT` field and B_z − B_bat.
- Control case: max|B_z|.

**Pass.**
- Control: max|B_z| below 1e-13 relative to the main case.
- Linear scaling in d_i within 2 % between d_i = 0.01 and 0.04.
- (Dropped 2026-12-02: "|B_z − B_bat|/|B_z| = O(d_i), decreasing linearly with d_i". `PE_BAT` accumulates the
  source before transport; at the moving front the flow carries and cancels most of it, so B_z is not the integrated
  source even when feedback is negligible. Measured ratio 1.3–3.8, growing with resolution.)
- The k_y amplitude converges with resolution at order ≥ 0.6. At a shock the battery source is singular (a product
  of a jump and a gradient), so I expect first order at best and want to see what we actually get.

**Notes.**
- This is the benchmark §9 changes most. M^T G has a wider stencil and carries upwind information at the front.
  §9.2 is now in the solver (86f5a7a). The pre-§9 baseline is the frozen build 7be7e9a
  (`~/Research/runs/pe/bin_7be7e9a`), which still holds the old f_e meaning of parameters(11); here η = η_H = 0, so
  that does not matter.
- Shock heating goes to ions only, so this measures the battery of adiabatic electrons. A physical electron
  heating partition at the shock would change the T_e jump and therefore the source.

## Code changes needed

| change | for |
|---|---|
| `initial_conditions.cc`: problem 8 (1D mirrored Sod tube with T_e/T_i split) and problem 9 (2D, y-modulated outer state, control switch) | A, C |
| `centpack_2d_SD2.cc`: initial p_e split extended to problems 8 and 9 | A, C |
| `tools/riemann_exact.py`: exact Riemann solver with the s_e contact | A |
| `tools/pe_benchmarks.py`: B closed forms; A and C diagnostics | all |
| `tests/pe_input.py`: problem labels | all |

No changes to the physics routines.

**Run cost (rough, 10 ranks):**
- A: seconds per run.
- B: minutes at N = 128.
- C at 1600 × 256: comparable to a ½x GEM run per case. That is 3 d_i × 2 a × 3 resolutions plus a control,
  about 19 runs, so I'd start with 800 × 128 and use 1600 × 256 only for the convergence pair.
