# Electron pressure in REGEN2d (IHMHD2d through v0.2): design note

Status: design only. No solver code is changed until this note is approved.
Branch `pe`, from v0.1 (b8f3e3d).

## 0. Goal and summary

Add the electron pressure term to the generalized Ohm's law

    E = -v x B' + (d_i/n)(J x B' - grad p_e) + eta J - eta_H lap J,     B' = B - d_e^2 lap B,

so that the code captures the Biermann battery, ∂_t B ∋ d_i ∇×(∇p_e/n) = −d_i ∇n×∇p_e/n². Total energy must stay exact
to round-off (Formulation B). When the feature is off, results must be bit-identical to v0.1.

Proposed design, in one paragraph:

- Evolve the electron entropy density `n s_e` with s_e = p_e/n^γ, as a 9th conserved component.
- Total energy (slot 7) keeps the total pressure p = p_i + p_e and receives the full Formulation B exchange Q, as it
  does now. The electron variable only decides how p is split, so it cannot break energy conservation.
- Write ∇p_e/n as ∇h_e − T_e ∇s, with h_e = γT_e/(γ−1) and s = ln(s_e)/(γ−1). Discretize ∇h_e as a node-gradient
  on the CT edges, so its discrete curl is zero by construction. The battery then comes only from the T_e∇s term:
  it is zero for a barotropic state to round-off.
- Add E_pe to the exported edge E* in the same way as E_hyper. Formulation B then books J·E_pe without any further
  change.
- Send resistive and hyper-resistive heating to electrons, as an entropy source. Numerical EM dissipation goes to
  the ions.

The notation follows the code: n ≡ ρ (the ion mass is 1), and electrons and ions share one γ = parameters(0).

## 1. Which variable to evolve

Continuous electron equations (adiabatic, plus heating Q_e ≥ 0), with u_e = v − d_i J/n:

    ∂_t ε_e + ∇·(ε_e u_e) + p_e ∇·u_e = Q_e,     ε_e = p_e/(γ−1)                          (1.1)
    ∂_t (n s_e) + ∇·(n s_e u_e) = (γ−1) n^{1−γ} Q_e,   s_e = p_e/n^γ                     (1.2)

Note that ∇·(n u_e) = ∇·(n v) because ∇·J = 0. This also holds discretely for the face J defined in §4.1.

| candidate | conservative form? | barotropic state preserved? | fit with Formulation B |
|---|---|---|---|
| p_e | no; needs p_e ∇·v and u_e·∇p_e terms | no, only to truncation error | the second energy equation must be reconciled with slot 7 |
| ε_e (electron energy) | no; needs p_e ∇·u_e, which has no flux form | no | two energy books, and the ion part p_i = p − p_e collects the difference |
| **n s_e (entropy)** | **yes**: flux n s_e u_e, plus a heating source | **yes**: uniform s_e stays uniform to round-off (§4.1) | **independent**: slot 7 stays the only energy |

Choice: **n s_e**, stored in un(:,:,8), with L = 9.

- It is a pure advection law with a positive source, so the CentPack central flux applies unchanged to the
  n s_e v part.
- The barotropic test then reduces to "s_e uniform stays uniform", and the discretization below guarantees that.
- Energy is not booked twice. Slot 7 is the total energy e_f = ½ρv² + p/(γ−1), and Formulation B keeps it exact
  for any E*. The ion pressure is the derived residual p_i = p − s_e n^γ.

Cost: the derived p_i can go negative if electrons are over-heated relative to what Q put into slot 7. Section 3
keeps Q_e ⊂ Q by construction. As a safeguard, the code tracks min p_i and aborts with a message if it goes
negative. It does not clip p_i, because clipping would hide errors.

The reversible work J·E_pe = −d_i J·∇p_e/n does not appear explicitly in (1.2). It is contained in the advection
by u_e: (1.1) can be rewritten as
`∂_t ε_e + ∇·(ε_e v) + p_e∇·v = d_i ∇·(H_e J/n) + J·E_pe + Q_e`, with H_e = γp_e/(γ−1).
For slot 7 to be consistent with this, the e_f flux must also carry the electron enthalpy flux −d_i H_e J/n (§4.2).
That flux is a pure divergence, so it telescopes and does not affect exactness.

## 2. ∇p_e/n on the staggered CT lattice and the J·E booking

### 2.1 Placement

In 2.5D, ∇p_e = (∂_x p_e, ∂_y p_e, 0). So E_pe has components only in E_x, which lives on the y-faces
(j, k+½), and E_y, which lives on the x-faces (j+½, k). These feed only the Bz update (Fx_xf = E_y,
Gy_yf = −E_x in `C_flux_em`). The node field E_z, and therefore Bx and By, are untouched. This is the correct
physics: ∇n × ∇p_e points along z.

### 2.2 Discrete form (curl-free gradient part)

Cell values are taken from the frozen un at the start of each EM half step (n and s_e are frozen during the
sub-cycle, like v):

    T_jk = s_e,jk n_jk^{γ−1},   h_jk = γ T_jk/(γ−1),   ℓ_jk = ln s_e,jk
    node average   f̄_{j+½,k+½} = ¼(f_{j,k} + f_{j+1,k} + f_{j,k+1} + f_{j+1,k+1})

    E^pe_y(j+½,k) = −d_i [ (h̄_{j+½,k+½} − h̄_{j+½,k−½})/Δy  −  T^x_{j+½,k} (ℓ̄_{j+½,k+½} − ℓ̄_{j+½,k−½}) / ((γ−1)Δy) ]
    E^pe_x(j,k+½) = −d_i [ (h̄_{j+½,k+½} − h̄_{j−½,k+½})/Δx  −  T^y_{j,k+½} (ℓ̄_{j+½,k+½} − ℓ̄_{j−½,k+½}) / ((γ−1)Δx) ]
    T^x_{j+½,k} = ½(T_jk + T_{j+1,k}),   T^y_{j,k+½} = ½(T_jk + T_{j,k+1})

This uses the identity ∇p_e/n = ∇h_e − T_e∇s_e (per particle, s = ℓ/(γ−1)).

In C_flux_em, after the upwinded face values are built and **before** the conducting-wall zeroing (exactly as is
done for E_hyper):

    Fx_xf(j,k) += E^pe_y(j+½,k),    Gy_yf(j,k) −= E^pe_x(j,k+½)

So the wall rule Ex = 0 on the wall y-faces also applies to E_pe. Bz's update per cell is

    ΔBz_jk/Δt_em ∋ −(E^pe_y(j+½,k) − E^pe_y(j−½,k))/Δx + (E^pe_x(j,k+½) − E^pe_x(j,k−½))/Δy.

**The h̄ part cancels identically.** Both terms reduce to the same four-node second difference
(h̄_{++} − h̄_{+−} − h̄_{−+} + h̄_{−−})/(ΔxΔy). The discrete battery is therefore

    ∂_t Bz_jk = −(d_i/(γ−1)) [ D_x(T^x D_y ℓ̄) − D_y(T^y D_x ℓ̄) ]_jk     ≈ −d_i ∇T_e × ∇s   (= −d_i ∇n×∇p_e/n²)

This is exactly zero when ℓ is uniform. That is the barotropic case p_e = s_0 n^γ, and the result holds whatever n
and T_e are. A direct form, ∇p_e / n_face, would leave an O(h²) spurious battery for barotropic states. The
barotropic test (§6.2) is designed to tell the two forms apart.

E_pe depends only on frozen fluid data, so it is computed **once per EM half step** (in `freeze_fluid`), not per
RK stage. Its cost is negligible.

### 2.3 J·E booking (Formulation B)

Formulation B defines the exchange per cell as

    Q_jk = −Δt_em Σ_s b_s A[div S_s]_jk − (w^{n+1} − w^n)_jk,    S_s = E*_s × B_s   (edge E* from C_flux_em)

That definition is **exact for any edge E***: it is the total energy minus the field energy. E_pe is added into
Fx_xf and Gy_yf before the `Eedge` export, so S, and therefore Q, include it automatically. The existing identity
Q = Δt Σ b_s A[J_s·E_s] + R_RK (EFB_CHECK) then contains the term Δt Σ b_s A[J_s·E^pe_s]. This is the reversible
work done on the electrons.

Where Q goes:

- **Slot 7 (e_f, total pressure) receives all of Q**, as it does now. This is the only quantity that enters the
  total energy, so exactness is unchanged.
- The electron entropy receives only the irreversible part Q_e (§3). The reversible J·E_pe is already in the
  u_e advection of n s_e.
- The ions take what is left: p_i = p − p_e.

With p_e on, Formulation B is used **also at d_e = 0** (`efb = de > 0 || pe_on`). The helpers already treat
d_e = 0 (B' = B, the G-term skipped). Formulation B at d_e = 0 has not been exercised yet, so §6 adds a check for
it.

## 3. Heating split between ions and electrons

| source | goes to | discrete per-cell amount (summed over sub-steps s, Butcher weights b_s) |
|---|---|---|
| Ohmic ηJ² | electrons (resistivity is electron–ion friction) | Q^η_jk = Δt_em Σ b_s η A[\|J^c_s\|²]_jk (all of it) |
| hyper-resistive η_H\|∇J\|² | electrons (electron viscosity) | Q^H_jk = f_eH Δt_em Σ b_s η_H A[\|∇_h J^c_s\|²]_jk |
| EM upwind dissipation, R_RK | ions (stays in p − p_e) | — |
| fluid central-scheme dissipation (shocks) | ions (already in e_f) | — |

Shock heating from the fluid scheme goes entirely to ions, so electrons are adiabatic across shocks. This is a modeling choice.

J^c is the compact current C^T B on the E lattices, the same current `efb_JE` uses. A[·] averages the link or edge
values to the cell, as `efb_JE` does.

These forms are positive by construction, so the electron entropy can only increase (a discrete second law).
They are not identical to the η or η_H part of J·E* on the edges, because the Ohmic E in `electric_field` uses the
reconstructed J. That mismatch only changes the split between species, not the total energy.

Entropy source, applied in `efb_apply` together with Q:

    (n s_e)_jk += (γ−1) n_jk^{1−γ} (Q^η + Q^H)_jk

f_eH = parameters(11) (default 1) is the fraction of the hyper-resistive heating that goes to electrons; Ohmic
heating always goes to electrons.

*Changed 2026-11-29.* Until then the same slot was f_e, the electron share of both η and η_H heating
(Q^η and Q^H each carried a factor f_e). Inputs with slot 11 = 1 give bit-identical results under either meaning.
An old input with f_e < 1 now means f_eH < 1 with all Ohmic heating to electrons, so the GEM run at f_e = 0.17
(2026-11-29, `docs/results/results.md`) is not reproduced by the same input file.

Keep η = η_H = 0 in the barotropic test: any heating makes s_e non-uniform and legitimately produces a battery.

Positivity: Q^η + Q^H ≈ the η and η_H part of Q, which is ≤ Q up to the R_RK and upwind terms. So p_i ≥ 0 is
expected but not guaranteed. The diagnostics report min p_i and min p_e alongside the existing min p.

### 3.1 Hyper-resistive energy flux (added 2026-11-24)

The positivity argument above fails locally for η_H. Q carries η_H J·(−∇²J), while electrons receive η_H|∇J|². The
two have equal box integrals, but they differ by a divergence:

    |∇J|² = J·(−∇²J) + ∇²(½|J|²)

On the flanks of the GEM sheet, J·(−∇²J) < 0 while |∇J|² > 0. The ions were drained there, and p_i < 0 at t ≈ 20.6
(T_e/T_i = 0.2, f_e = 1). The fix keeps the electron heating Q^H, which stays positive, and gives e_f the missing
divergence as a hyper-resistive energy flux, so the total pressure gets the same local heating.

Discrete form, per EM sub-step stage s (stage field B_s, Butcher weight b_s):

    P_jk   = ½ A[|J^c_s|²]_jk                                  (the cell average used in Q^η, cells j, k incl. one ghost layer)
    F_j+½,k = −η_H (P_j+1,k − P_jk)/Δx,   G_j,k+½ = −η_H (P_j,k+1 − P_jk)/Δy
    G = 0 on the conducting-wall faces (k+½ = 1½ and K+1½)
    D_jk   = −(F_j+½,k − F_j−½,k)/Δx − (G_j,k+½ − G_j,k−½)/Δy
    e_f,jk += Δt_em Σ_s b_s D_jk                                (in efb_apply, beside Q; independent of f_e)

Exactness: Σ_jk D_jk ΔxΔy telescopes to the boundary fluxes. These are zero at the walls, cancel under periodicity,
and cancel across ranks, because both ranks evaluate the shared face from the same ghost data. The total energy
therefore stays exact to round-off. Q, the EFB_CHECK identity and the EDRIFT sum are unchanged, because D enters
e_f only. Locally, e_f now receives η_H J·(−∇²J) + η_H ∇²_h(½|J|²) = η_H|∇J|² + O(h²), so the electron heating
f_e Q^H is matched cell by cell up to truncation error instead of up to an O(1) redistribution. With pe off,
D is not computed, and v0.1 bit-identity is untouched.

## 4. Fluid step changes

### 4.1 n s_e advection

1. **v part.** f(8) = n s_e v_x in `flux_x`, and the same in y. It goes through the unchanged CentPack central
   scheme, with component 8 added to `fluid_comp`. Minmod applied to n s_e = s_0 n is s_0 × minmod(n) up to
   rounding, and the LxF term uses the same speed as for mass. So uniform s_e is preserved to round-off.

2. **Hall part.** The flux −d_i s_e J_n is added in `evolution_inertia` like `efb_stress`. B is frozen during the
   fluid step, so J is evaluated once per step. The face-normal in-plane current comes from the node average of
   cell Bz:

        J_x(j+½,k) = (B̄z_{j+½,k+½} − B̄z_{j+½,k−½})/Δy,   J_y(j,k+½) = −(B̄z_{j+½,k+½} − B̄z_{j−½,k+½})/Δx

   Its cell divergence vanishes identically (the same four-node cancellation as §2.2). So ∇·(n u_e) = ∇·(n v)
   discretely as well.

   The Hall flux is upwinded on the reconstructed s_e, where s_e,L/R = (n s_e)_L/R / n_L/R from u_E/u_W and u_N/u_S:

        F^H = −d_i [ J_n ½(s_L + s_R) + ½|J_n|(s_R − s_L) ]   (= −d_i J_n s_upwind, upwind for the velocity −d_i J_n)

   Its dissipation is proportional to the jump in s_e, not in n s_e, so it is zero when s_e is uniform.

3. Walls: J_y is set to zero on the wall y-faces in F^H and in §4.2, so there is no electron flux into the conductor.

### 4.2 e_f (slot 7) enthalpy flux

`efl_rhs` gains the flux H_e u_e = −d_i H_e J_n/n (corrected 2026-11-29; the original text and code had −d_i H_e J_n, see §9.1), with H_e = γ/(γ−1)·p_e evaluated on the same upwind side as F^H and using
the same J_n. It is a divergence, so the total energy stays exact (telescoping, with the wall face zero). It makes
the ion equation obtained from (slot 7) − (1.1) free of electron terms.

Momentum is unchanged. The fluid already feels −∇p with the total p. E_pe adds no force in single-fluid form.

## 5. Time step

- **EM sub-cycle:** no new limit. E_pe is frozen during the sub-cycle, so it acts as a source in Faraday's law and
  adds no eigenvalue. Kinetic-Alfvén physics in Hall MHD with β > 0 (ω ≈ k_∥ k_⊥ d_i c_s at large k) is already
  present through the total pressure in the existing code. At fixed total p, splitting off p_e does not add a
  speed (see §6.4).
- **Explicit EM–fluid coupling:** the battery feedback loop (Bz → in-plane J → u_e → s_e) runs at the drift speed
  v_* ~ d_i T_e/(B L_n). For GEM with T_e/T_i = 0.2: T_e ≈ 0.08, L_n ≈ λ = 0.5, B ≈ 1, so v_* ≈ 0.17. That is well
  below the fast speed already in the fluid CFL, so no constraint is added. It is printed once at start-up.
- **Fluid CFL:** the Hall advection of s_e is a new explicit transport with speed d_i|J_n|/n. When p_e is on,
  `time_step_2d` takes max(|v| + c_f, |v − d_i J/n|) per direction. This is a core-file change (ORIGINAL/NEW),
  guarded so that L = 8 is untouched. For GEM, max d_i J/n ≈ B0/λ = 2 in the sheet, comparable to the current
  speed, so the 1x fluid step may shrink slightly.

## 6. Inputs

| slot | name | default | meaning |
|---|---|---|---|
| parameters(10) | Te_Ti | 0 (also when par_count < 11) | initial T_e/T_i. 0 means off. GEM uses 0.2 |
| parameters(11) | f_eH | 1 | fraction of η_H heating given to electrons; Ohmic heating all to electrons (was f_e, the share of both, until 2026-11-29; see §3) |

- **L = 9 is required if and only if Te_Ti > 0.** Any other combination aborts with a message. L = 8 with Te_Ti = 0
  is the v0.1 code path.
- Initialization: p_e = Te_Ti/(1 + Te_Ti)·p, and un(:,:,8) = p_e n^{1−γ}. For GEM, p = ½n, so T_e is uniform and the
  initial battery is zero, as it should be.
- `boundary_conditions`: the wall parity rule currently requires L == 8. It becomes L == 8 or L == 9, with
  component 8 even.

## 7. Test plan

The serial and unit-level parts can be done without MPI. All mpirun steps wait until `pgrep -fl mpirun` is
empty, run one at a time.

1. **Bit-identity, p_e off.**
   - `tests/regress_de0.sh` (GEM 1x, d_e = 0, 10 ranks): unchanged pass.
   - New `tests/regress_de02.sh`: build v0.1 (b8f3e3d) into `IHMHD2d_v01`, then run `samples/input_gem_1x`
     (d_e = 0.2, η_H = 1e-4) to t = 1 with both binaries. Require `cmp` equality of every field file,
     energy_log.txt, the canonical dt / EM sub-step lines and the EDRIFT lines.
   - Also: Te_Ti = 0 with par_count = 12 must equal par_count = 10.

2. **Barotropic check (no battery).** Periodic box, B = small uniform Bx, v = 0, η = η_H = 0. Use
   n = 1 + 0.3 cos x cos y and p_e = s_0 n^γ, with the ions also barotropic so that total p ∝ n^γ and flow develops.
   - Requirement: max|Bz| / (d_i max|∇n||∇p_e|/n² · t) ≤ 1e-12 up to t = 5.
   - Requirement: max|s_e − s_0|/s_0 at round-off.
   - Control run: the direct-form E_pe (compile-time switch, test only) shows a nonzero O(h²) Bz. This confirms
     the test is sensitive.

3. **Battery test with crossed gradients.** Periodic box, B = 0, v = 0,
   n = n_0(1 + a cos k_x x), T_e = T_0(1 + b cos k_y y), and p_i = P_0 − n T_e, so total p is uniform and there is
   no initial flow.
   - Analytic: ∂_t Bz = −d_i (∂_x n)(∂_y T_e)/n = −d_i a k_x b k_y T_0 sin(k_x x) sin(k_y y) / (1 + a cos k_x x).
   - Measure Bz/t at t ≪ 1 (Bz → J → Hall effects enter at O(t²)). Check the L∞ and L2 error against the
     cell-averaged analytic rate at N = 32, 64, 128. Expect 2nd order.
   - The same run with EDRIFT must show Etot constant.
   - Run on 1 rank (serial mpirun -np 1, tomorrow) and on 4 ranks, which must give the same result.

4. **Linear waves.** In a uniform plasma, ∇×(∇δp_e/n_0) = 0. The linear advection of δp_e by u_e also equals
   advection by v, because ∇·J = 0. So, **with one γ for both species, the linear dispersion relation depends only
   on the total p, not on T_e/T_i.** The discrete form in §2.2 keeps this exactly: the h-term is a gradient, and
   the T∇s term is linear only through T_0∇δs. So the test is:
   - Oblique propagation, B_0 = (cos θ, sin θ, 0) with θ = 60°, k along x, d_i = 0.5, d_e = 0.1, β = 1. Run
     Te_Ti = 0, 0.2, 1 at the same total p.
   - All three must match the Hall-MHD-with-d_e oblique dispersion relation. A 6×6 linear eigenproblem solved
     numerically in `tools/oblique_dispersion.py` gives the fast, Alfvén/KAW and slow branches. Use the same
     matrix-pencil fit as `whistler_dispersion.png`.
   - The three runs must agree with each other to O(ε²) of the amplitude.
   - A separate γ_e (which would give p_e a linear signature) is out of scope.
   - The 1D wave test cannot exercise E_pe or the Hall flux of n s_e: both vanish with no y-variation, and one γ gives no
     linear p_e signature. The p_e physics therefore rests on the battery, barotropic and entropy-budget tests.

5. **Formulation B at d_e = 0.** p_e on, d_e = 0, GEM 1x to t = 5 with EDRIFT=1 and EFB_CHECK=20. Etot must be
   constant to the printed digits, and the EFBCHK residuals must be at round-off. This is the first use of
   Formulation B without inertia.

6. **GEM 1x, η_H = 3e-3, T_e/T_i = 0.2, d_e = 0.2, to t = 40, compared with the Te_Ti = 0 run.**
   - Reconnected flux ΔΦ(t) and the peak rate.
   - Etot drift.
   - min p_i and min p_e.
   - Battery-generated Bz: the anti-symmetric part of Bz under y → −y, which is beyond the Hall quadrupole.
   - The u_y mirror error with `tools/mirror_check.py`.
   - The ion/electron heating partition.
   - Expectation: the battery is small (T_e is uniform initially, so it is seeded only by compression and Ohmic
     heating), and ΔΦ is close to the p_e = 0 run at fixed total p. A large difference would itself be suspect.

## 8. Files to change

All edits follow ORIGINAL/NEW (the original code is kept commented). No README or NOTICE changes.

| file | change |
|---|---|
| `src/physics/electron_pressure.cc` (new) | `pe_edge_field` (§2.2), `pe_hall_flux` and face J (§4.1), `pe_heating` (Q^η, Q^H, §3), `pe_init` |
| `src/physics/C_flux_em.cc` | optional `const doublearray3d* E_pe` argument, added to Fx_xf and Gy_yf before the wall zeroing (null = v0.1) |
| `src/physics/evolution_inertia.cc` | pe switch; efb also when pe is on; E_pe in `freeze_fluid`; component 8 in `fluid_comp`; Hall flux and enthalpy flux in the efb fluid stages; Q_e accumulation and entropy source in `efb_apply` |
| `src/physics/flux_x.cc`, `flux_y.cc` | f(8) = n s_e v_x (respectively v_y) when L > 8 |
| `src/core/time_step_2d.cc` | Hall-advection speed when pe is on (§5) |
| `src/physics/boundary_conditions.cc` | wall parity for L == 9 (component 8 even) |
| `src/physics/initial_conditions.cc` | p_e split for problems 0–3; new problem 4 (battery) and problem 5 (oblique wave) |
| `src/core/centpack_2d_SD2.cc` | initial p_e split; W_e = Σ p_e/(γ−1) dA in a separate `pe_log.txt` when L = 9 (energy_log.txt is unchanged). The L / Te_Ti check and the min p_i / min p_e line (`PE`) are in `evolution_inertia.cc` |
| `src/physics/writeout.cc` | `pe_files` output when L == 9 |
| `include/centpack_2d_SD2.h` | declarations and the C_flux_em signature |
| `samples/input_gem_1x_pe`, `input_battery`, `input_barotropic`, `input_oblique` (new) | inputs for §7 |
| `tests/regress_de02.sh` (new), `tests/test_battery` (new) | §7.1 and §7.3 |
| `tools/oblique_dispersion.py`, `tools/battery_check.py` (new) | analytic references |

The Makefile is unchanged (it uses wildcards). Only the `test` target gains the new scripts.

## 9. Addendum (2026-11-29): electron-energy consistency of the Hall transport

### 9.1 Snapshot test and finding

GEM 1×, T_e/T_i = 0.2, f_e = 1 lost p_i positivity at t ≈ 29.77, on the separatrix of the left exhaust
((−4.77, +0.99) at t = 29.5). There, p = 0.249 and p_e = 0.237, the ion entropy has a narrow trough (0.07 against
about 0.7 on either side), and the Hall drift |d_i J/n| ≈ 1.25 is about ten times the ion speed.

The test was done offline from the t = 28.5 and t = 29.5 outputs, with the code's own operators: `pe_face_current`,
`reconstruction_2d_SD2` with minmod3 (α = 1.3), the upwind face rule of `pe_fluid_rhs`, `pe_edge_field`, and the
qc, qd terms of `efb_JE`. The script is `tools/pe_hall_consistency.py`. Per cell, at fixed n (∇·J = 0, so the
Hall step does not change n):

    A = n^{γ−1} R_s/(γ−1)      electron energy change implied by the Hall flux of n s_e (p_e is linear in n s_e at fixed n)
    B = R_e + A[J·E_pe]        what e_f receives for electrons (enthalpy-flux divergence plus the edge work in Q)

In the continuum A = B pointwise.

**Result: the mechanism suspected in the previous report (upwind mixing at s_e jumps) is not the primary cause.
The cause is an error in §4.2.** The code uses F_e = −d_i J_n H_e (`pe_fluid_rhs`: `cH*s*pow(nn, gamma)`), but the
electron enthalpy flux is H_e u_e = −d_i J_n H_e/n. The code's flux is n times too large.

- **Manufactured fields** (smooth periodic n, s_e, B_z; N = 64, 128, 256):
  - A converges to the exact rate at first order (2.0e-2, 1.0e-2, 5.3e-3).
  - A[J·E_pe] converges at second order (3.2e-3, 8.0e-4, 2.0e-4).
  - R_e as coded does not converge (error 0.33 at every N, against |exact| = 0.37).
  - With the 1/n restored, |A − B| converges at first order (1.3e-2, 6.9e-3, 3.5e-3).
- **GEM snapshots, as coded:**
  - |A − B|/(|A| + |B|) ≈ 1 in every bin of the s_e jump. The error is O(1) everywhere the Hall current is active,
    not concentrated at s_e jumps.
  - At the p_i minimum (t = 29.5), A − B = +0.084, which is +1.5 % of p_i/(γ−1) per fluid step. That drains the
    ions there in about 65 steps (about 0.2 time units), consistent with the observed collapse.
- **GEM snapshots, with the 1/n restored:**
  - The median relative residual is 0.7–1 % for s_e jumps below 0.1 and 2.5–6 % for jumps above 0.1. A few cells
    reach 30 %. Both signs occur.
  - The largest per-step ion-energy change is 1.7e-3 (t = 29.5) and 2.0e-3 (t = 28.5) of p_i/(γ−1), about ten
    times smaller than as coded. It is mixed in sign, not a one-sided drain.
  - This remainder is the truncation-level inconsistency: the transport and the work use different discrete
    operators. It does grow at s_e jumps, so the mixing mechanism exists but is secondary.

None of the earlier tests could see the error. The barotropic and battery tests have B = 0 or B_z/t at t ≪ 1, so
J = 0. The entropy budget and EDRIFT are insensitive to it, because F_e is still a conservative flux. The error
changes only the split of the total pressure between ions and electrons.

Proposed order: (1) fix the 1/n (one line, plus this note) and rerun GEM; (2) the consistent scheme of §9.2,
whether or not (1) suffices, because it makes the split exact by construction instead of up to truncation error.

### 9.2 A discretely consistent Hall transport

The goal is that, per cell, the electron energy change implied by the n s_e update equals the electron share of
the e_f change, with (i) total energy exact, (ii) s_e uniform → zero battery, and (iii) electron entropy
non-decreasing.

**Continuum split.** With φ = n^{γ−1}/(γ−1), so that p_e/(γ−1) = φ·(n s_e):

    E_pe = −d_i ∇p_e/n = E' − d_i ∇T_e,   E' = −d_i s_e ∇φ = −d_i s_e n^{γ−2} ∇n

(using ∇p_e/n − ∇T_e = s_e n^{γ−2}∇n). The work of E' is J·E' = −p_e ∇·u_e, the compression work that goes with the
internal-energy flux φ (n s_e) u_e.

∇T_e is curl-free, so only E' drives the battery (∇×E_pe = ∇×E'). The work of −d_i∇T_e is the pure divergence
−d_i∇·(T_e J), the p_e u_e part of the enthalpy flux. Dropping the curl-free part from the edge field and
using the internal-energy flux instead of the enthalpy flux leaves B unchanged and removes one pair of terms
that would otherwise have to cancel.

**Discrete form (per EM stage, stage field B_s; uniform mesh).**

1. Face current, as now: J_n,f = (M J^c)_f. The normal current on a fluid face is the 4-point average of the compact
   tangential current on the adjacent faces of the other orientation (exactly what `pe_face_current` computes
   from node B_z).
2. Entropy flux, as now: F_s,f = −d_i J_n,f s_f^up, with s_f^up the upwind reconstructed s_e. Upwinding keeps s_e
   within bounds, and the transport conserves Σ n s_e exactly, so (iii) holds with the heating Q_e ≥ 0.
3. Face force: G_f = −d_i s_f^up (φ_R − φ_L)/h. This is the exact per-face identity
   φ_R F_s,f − φ_L F_s,f = h J_n,f G_f.
4. Edge field: E_pe := M^T G, where M^T is the transpose of the averaging in 1. For example, E_x on the y-face
   (j, k+½) is the average of G on the four x-faces (j±½, k), (j±½, k+1). Then
   Σ_edges J^c E_pe = Σ_faces (M J^c) G = Σ_faces J_n G = Σ_faces F_s Δφ/h exactly, for every B (summation by parts
   through M).
5. e_f flux: F_e,f = φ̄_f F_s,f + X_f. Here φ̄_f is the face average and X_f is the local transfer flux that moves each
   product J^c_e G_f from the cells adjacent to edge e (the A[·] booking in Q) to the cells adjacent to face f.
   Each such move is between diagonal neighbours and goes through one face pair, so X is a 3×3-stencil flux.
6. Time: move the Hall transport of n s_e from the fluid step into the EM sub-cycle, with the same SSP-RK3 stages,
   the same stage B_s and the same weights b_s. Recompute E_pe and the face currents per stage. n and φ are frozen
   in the EM step, so φ_c Δ(n s_e)_c = Δt Σ b_s φ_c(−div F_s)_c exactly.

**Properties.**

- **(i) Total energy exact.** Q is still total minus field energy, F_e is a face flux (telescoping; wall faces
  zero), and X is conservative. Exact to round-off, as now.
- **Local consistency.** Per cell, the electron share of the e_f change, Δt Σ b_s(A[J^c·E_pe] − div F_e), equals the
  implied φ_c Δ(n s_e)_c up to R_RK, the RK residual of the field energy (1e-10 relative, which goes to ions as
  now). It is an identity, not a truncation statement.
- **(ii) Zero battery for uniform s_e.** Then G_f = −d_i s ∇_f φ is a face gradient of the cell field φ. M^T of a face
  gradient has zero discrete curl. Componentwise, both curl terms equal
  (φ_{j+1,k+1} − φ_{j+1,k−1} − φ_{j−1,k+1} + φ_{j−1,k−1})/(4h²). So B_z is unchanged to round-off.
- **(iii) Entropy.** Σ n s_e changes only by Q_e ≥ 0. The transport is conservative and upwind (bounded).

**Is the combination achievable?** Yes, all three properties and local consistency together. The price is:

- **Battery stencil.** The battery now comes from M^T G. Its stencil is wider (3×3), and it carries the upwind
  choice of s_f^up, a first-order term near s_e jumps that vanishes for uniform s_e. In smooth regions the
  limited reconstruction keeps it second order. The battery convergence test (§7.3) must be rerun; I expect second
  order there, because the battery IC is smooth.
- **Where the transport lives.** The Hall transport of n s_e moves into the EM sub-cycle, which already runs at the
  whistler time step (smaller than the Hall-advection limit). E_pe is recomputed per stage.
- **Left to ions, as now.** R_RK, the Ohmic mismatch of §3 (compact against reconstructed J in E*) and the fluid
  shock heating. So p_i ≥ 0 is still not guaranteed in principle, but the O(1) and truncation-level electron/ion
  mis-booking is gone.

What would have to give if any of these were dropped:

- **Keeping the current E_pe** (node gradient of h minus T∇σ). Its compact-J work and the Hall transport use
  different J stencils (compact against 4-point averaged). These agree only globally and only to truncation
  error, so per-cell consistency gives.
- **Requiring E_pe to come only from cell-centred gradients** (no upwind information). Then the dissipative part of
  the s_e flux has no field counterpart, so either local consistency or (iii) gives.

### 9.3 Tests to add

- **Unit test (no run):** the snapshot identity on manufactured fields. φ_c(−div F_s)_c = A[J^c·E_pe]_c − div F_e,c
  to round-off (not truncation), on 1 and 4 ranks, periodic and walled.
- **Rerun** barotropic (§7.2), battery convergence (§7.3), the d_e = 0 Formulation B check and the entropy budget,
  then GEM with f_e = 1 and f_e = 0.17.

### 9.4 Implementation (2026-11-29)

- **`pe_hall_stage`** (`electron_pressure.cc`) implements steps 1–5 for one EM stage.
  - Inputs: the stage state (n frozen; n s_e and B_z at the stage).
  - Outputs: E_pe = M^T G; Rq = −div F_s; Ref = φ Rq − A[J^c·E_pe].
  - The reconstruction of n and n s_e is that of `reconstruction_2d_SD2` on a uniform mesh.
- **Step 5 in direct form.** The step adds Ref to e_f. Ref equals −div(F_e − φ̄F_s) = −div X, and its box sum is zero
  by summation by parts through M. So it is the conservative 3×3 transfer of step 5, computed as its divergence; no
  explicit face flux X is needed.
- **Electron/ion booking.** The edge work A[J^c·E_pe] reaches e_f through Q, and Ref adds φ Rq minus that same edge
  work. The electron share of the e_f change is therefore φ Rq per cell, up to R_RK.
- **Step 6, in `efb_substep`.**
  - Per stage: `pe_hall_stage`, then `em_rhs` (C_flux_em adds E_pe), then n s_e ← a_0 (n s_e)_0 + a_1 (n s_e + Δt_em Rq),
    the same Shu-Osher stage as B.
  - e_f accumulates Δt_em b_s Ref and receives it in `efb_apply`.
  - `PE_BAT` accumulates Δt_em b_s (−curl E_pe) per stage.
- **Fluid step.** The Hall flux of n s_e and the enthalpy flux of e_f are removed from the fluid step; the lines are
  kept commented. The fluid step still advects n s_e with v.
- **No longer called by the step:** `pe_edge_field` and `pe_fluid_rhs`, both kept for reference.
- **Walls.** J_n, F_s and G are zero on the wall y-faces, and Ex is zero on the wall edges, as in C_flux_em. The compact
  J_x on a wall edge is zero (B_z is even), so the summation by parts holds with walls.
  - With uniform s_e, the curl of M^T G is not zero in the first cell row: G is zero on the wall faces and Ex is
    forced to zero. A wall-adjacent battery remains for uniform s_e. The old scheme had the analogous one, from
    Ex = 0 on the wall edge.
- **Offline checks** (random periodic fields, a NumPy replica of `pe_hall_stage`):
  - Σ φ Rq − Σ A[J^c·E_pe]: 1e-17 relative.
  - Σ Ref / Σ|Ref|: 2e-17.
  - max|curl E_pe| for uniform s_e: 1e-16.
  - `tools/pe_hall_consistency.py --sec9` on a walled GEM snapshot: A − B 1.6e-16 relative.
- **Tests.** `tests/test_pe_hall.sh` now requires A − B and Σ Ref at round-off (it previously required first-order
  convergence of A − B).

## 10. Open issues

- **Wall-row battery with uniform s_e (§9.4).** With conducting walls, E_pe = M^T G has a nonzero curl in the cell
  row next to each wall even when s_e is uniform: G is zero on the wall faces, and Ex is forced to zero on the wall
  edges. A spurious battery B_z therefore appears along the walls. **Fix before any magnetogenesis setup that uses
  conducting walls.** Periodic setups are not affected.
  *Status 2026-12-01:* fixed by §10.1 (implemented with energy option (b)) and §10.1a.

### 10.1 Wall rule for E_pe (designed 2026-12-01; implemented 2026-12-01 with energy option (b), see §10.1a)

**Cause of the wall-row battery.** With the mirrored ghost rows of a conducting wall (n, n s_e and B_z even), φ is
even across the wall. So G on the wall faces is zero by construction, which is also what `pe_hall_stage` sets. The
full M^T G stencil therefore gives, on a wall edge,

    Ex_wall(j) = ½ (G_x(j−½, r) + G_x(j+½, r)),   r = the first interior row,

and with uniform s_e that is −(Ψ(j+1, r) − Ψ(j−1, r))/(2 dx), Ψ = d_i s_e φ = d_i T_e/(γ−1). This is a tangential
gradient, and M^T G is then curl-free everywhere, including the wall rows. The artifact comes from C_flux_em setting
the total Ex to zero on the wall edge after E_pe has been added. That removes a gradient, which induces B_z in the
wall row: an O(1/h) source in one cell.

**Physics.** At a perfect conductor only the total tangential E must vanish. The gradient part −∇Ψ of E_pe is
cancelled by the conductor's electrostatic potential (the wall is an equipotential) and induces nothing. The
non-gradient part, the battery EMF (d_i/(γ−1)) T_e ∇ ln s_e, is shorted by the conductor.

**Proposed rule.** On the wall edges, keep the gradient part of E_pe and zero the rest:

    Ex_pe,wall(j) = −(Ψ(j+1, r) − Ψ(j−1, r))/(2 dx),   Ψ = d_i (n s_e/n) φ on the first interior row

This is added to the edge field after C_flux_em's wall zeroing, so the ideal, Hall, η and η_H parts stay zero on the
wall as now. The other E_pe edges are unchanged.

**Offline verification.** The script is `tools/pe_wall_check.py`, a replica of `pe_hall_stage` with the C++ index
layout and wall ghosts, on N × N cells. n varies along and normal to the wall, and B_z ≠ 0 at the wall, so J_n has
both signs and upwinding is exercised. This is the barotropic configuration, uniform s_e, with walls.

| N | uniform s_e, current rule: max\|curl E_pe\| in the wall rows | uniform s_e, proposed rule | interior (both rules) |
|---|---|---|---|
| 32 | 0.62 | 1.2e-15 | 2.9e-16 |
| 64 | 1.25 | 4.6e-15 | 5.7e-16 |
| 128 | 2.48 | 1.9e-14 | 1.6e-15 |

- With uniform s_e, the battery is zero to round-off everywhere, including the wall rows.
- The current rule grows like 1/h, as expected for a one-cell source.
- The energy identities are unchanged. Σ φ R_q − Σ A[J^c·E_pe] stays at 1e-17, because the compact J_x on a wall edge is
  zero (B_z even), so Ex_wall does no J·E work.

**Varying s_e.** With s_e = 0.3 (1 + 0.2 sin(x + y)), the proposed rule leaves a wall-row source that also grows like
1/h: 0.50, 0.97, 1.92, 3.77 at N = 32 to 256. Its integral across the cell, curl × dy, converges at first order to
the shorted EMF E_ng = (d_i/(γ−1)) T_e ∂_x ln s_e at the wall: the difference is 9.3e-3, 4.4e-3, 2.2e-3, 1.1e-3, with
max|E_ng| = 0.093.

So this remainder is a finite flux per unit length that the conductor injects by shorting the battery EMF. That
belongs to the model (a perfect conductor in contact with an electron-temperature gradient along it), not to the
discretization. The cell value grows like 1/h because the source is a surface source.

Consequence for magnetogenesis: with conducting walls, the walls themselves generate battery flux wherever T_e and
s_e vary along them. Either a setup keeps s_e uniform along the walls, or it uses periodic y, or this surface source is
part of the physics being studied.

**Energy: a question for review.** With the proposed rule, Ex_pe,wall ≠ 0 carries a Poynting flux through the wall,
−Ex B_z = Σ Ψ J_y,wall per unit length (by parts along the wall, J_y,wall = −∂_x B_z). In the continuum, the conductor's
electrostatic potential carries the opposite flux, so nothing crosses an equipotential wall. Discretely there are two
choices:

- **(a)** Let the flux through. The per-cell identity Q = Δt Σ b A[J·E] + R_RK holds as now, but total energy then
  changes by Σ Ψ J_y,wall dx dt, and EDRIFT stops being zero in walled runs.
- **(b)** Book the potential's flux. Omit the gradient-part wall flux from the Poynting divergence (efb_divS) and add
  Δt Ψ J_y,wall/dy to the e_f of the wall-row cells (the work of the potential on the current entering the wall).
  Total energy stays exact, and only the wall-row cells differ from the edge J·E booking, by that surface term.

I recommend (b): it keeps EDRIFT at round-off, which every walled test relies on. Both need efb_divS to tell the E_pe
wall part apart, so E_pe on the wall edges stays a separate array.

**Code changes (after review).**
- `pe_hall_stage`: compute Ex_wall from Ψ, in a separate array `E_pe_wall`.
- `C_flux_em`: after the wall zeroing, Gy_yf(j, 1) −= E_pe_wall(j, bottom) and Gy_yf(j, K+1) −= E_pe_wall(j, top), with
  ORIGINAL/NEW.
- `efb_divS` or the exported edge: option (b) above.
- `PE_BAT`: use Ex_wall in place of 0.

Tests:
- The barotropic test with walls: a new problem 5 variant with y walls and uniform s_e. B_z must stay at round-off,
  including the wall rows.
- EDRIFT on GEM.
- EFB_CHECK.
- regress_de0 and regress_de02, which are unaffected because the change is inside pe_on.

### 10.1a Wall-face Hall current and the wall energy booking (2026-12-01, implemented)

**Failure that led here.** Problem 10 (the barotropic state of problem 5 with conducting y walls; s_e uniform, B = 0)
with the §10.1 wall rule: B_z grew from round-off by about ×10 per step in the wall rows (field energy 1e-33 at the
first step), and p_i went negative at t = 0.59. With the original rule (wall Ex = 0) the same problem also fails
(t = 0.75), there through the O(1) one-cell source of §10.1, which hides whether the loop below was present too.

**Cause.** §9.2 set J_n = F_s = 0 on the wall y-faces. The compact current J^c is fine at the wall (J^c_x = ∂_y B_z = 0
on a wall edge, B_z even), but J_n = M J^c with its wall-face component forced to zero is not divergence-free in the
wall row wherever B_z varies along the wall: there J_y,wall = −∂_x B_z ≠ 0. Then Rq = −div F_s = d_i s div J_n ≠ 0
there even for uniform s_e (offline: 0.96, 1.89, 3.72 at N = 32, 64, 128; interior 1e-15). The wall-row s_e then
varies along the wall, which is the shorted EMF of §10.1, which makes B_z in the wall row, which makes J_y,wall: a loop.
It is in the committed §9.2 code, independently of the §10.1 Ex rule, so it was present in the §9 GEM runs (its
wall-row `PE_BAT` values are marked as affected in `results.md`).

**Rule.** The wall-face J_n is the current the field solver implies: the same corner-averaged formula as in the
interior, J_y = −(B̄_z(j) − B̄_z(j−1))/dx with B̄_z at the wall corners from the mirrored B_z ghosts. That is,
`pe_face_current` without its wall zeroing. Electrons carry their entropy across the wall with it:
F_s,wall = −d_i J_y,wall s^up, where s^up is the same from both sides (mirrored reconstruction, qS(K+2) = qN(K+1)). G
stays zero on the wall faces (φ even). E_pe = M^T G is unchanged: G_wall = 0, so no new wall term appears in M^T G.

With this J_n, div J_n = 0 in every cell (the corner-average curl identity holds with the ghosts), so for uniform s_e
Rq = s div(−d_i J_n) = 0 in the wall rows as in the interior.

**Energy.** Summation by parts of Σ φ Rq over the cells, with F_s on the wall faces:

    Σ_cells φ Rq h²  =  Σ_interior faces h J_n G h  +  B_wall,
    B_wall = Σ_j dx [ φ(j,2) F_s(j,1) − φ(j,K+1) F_s(j,K+1) ]        (electron enthalpy flux into the walls, sign: in)

and Σ_faces J_n G = Σ_edges J^c·(M^T G) as before (G_wall = 0), so Σ Ref = B_wall instead of zero. The electron
enthalpy carried into the conductor is booked into the wall-row e_f:

    Ref(j,2)   −= φ(j,2) F_s(j,1)/dy,      Ref(j,K+1) += φ(j,K+1) F_s(j,K+1)/dy,

so Σ Ref = 0 again and n s_e (hence p_e) still changes by the full Rq. Locally, the electron energy that leaves into
the wall goes to the ions of the wall-row cell. Together with option (b) of §10.1 (the Poynting flux −Ex,wall B_z of the
gradient-part wall Ex, booked into the wall-row e_f), nothing crosses the wall and the total energy is exact.

In the continuum the two wall terms are equal and opposite up to a tangential divergence: Poynting out
B_z ∂_x Ψ, enthalpy out φ F_s,y = −Ψ J_y = Ψ ∂_x B_z, sum ∂_x(Ψ B_z). So the two bookings together move energy along
the wall row, and their wall integral vanishes. Discretely they are booked separately, and each keeps the total exact.

**Offline verification** (`tools/pe_wall_flux_check.py`): the pe_hall_stage replica evolved with SSP-RK3, n frozen,
B_z by −curl E_pe and n s_e by Rq, to t = 1. Maxima over all stages:

| wall J_n | s_e | N | steps | max\|Rq\| wall rows | max\|curl E_pe\| wall rows | Σ(divS − P_w) | Σ Ref | max\|s/⟨s⟩ − 1\| |
|---|---|---|---|---|---|---|---|---|
| zero (§9.2) | uniform | 32 / 64 / 128 | 25 / 51 / 102 | 3.6 / 13 / overflow | 5.8 / 19 / overflow | 1e-17 | 1e-16 | 0.83 / 0.51 / nan |
| mirrored (§10.1a) | uniform | 32 / 64 / 128 | 25 / 51 / 102 | 4e-16 / 1e-15 / 2e-15 | 2e-15 / 8e-15 / 9e-14 | 5e-18 | 5e-17 | 3e-16 / 8e-16 / 3e-15 |
| mirrored (§10.1a) | varying | 32 / 64 / 128 | 25 / 51 / 407* | 0.23 / 0.71 / 1.8 | 1.3 / 4.7 / 17.5 | 1e-17 | 1e-16 | 0.31 |

Σ(divS − P_w) and Σ Ref are relative to Σ|Ref| + Σ|divS|: the Poynting flux of E_pe through the wall equals its
booking, and the redistribution sums to zero, at every stage. With uniform s_e the wall-row Rq and battery stay at
round-off over all stages. (*) With varying s_e at N = 128 the offline evolver's explicit step dt = 0.2 dx is unstable
everywhere, interior included (battery plus Hall entropy transport is dispersive, like a whistler, so the step must
scale like h²); at 0.05 dx and 0.025 dx it is stable and the two agree. The solver's EM step is set by its own
whistler CFL. The varying-s_e wall source grows like 1/h: the surface EMF of §10.1.

**Implementation.**
- `pe_hall_stage`: `pe_face_current(..., 0, ...)` (no wall zeroing); F_s kept on the wall faces, G zeroed there;
  wall Ex = −∂_x Ψ (§10.1); Ref books the wall enthalpy flux as above.
- `C_flux_em`: after the wall zeroing, the E_pe wall Ex is added back.
- `efb_substep`: the wall part of efb_divS (the Poynting flux of the wall Ex) is added to the wall-row e_f through eHf
  (option (b)); eDiv keeps it, so the per-cell EFB check is unchanged.
- `PE_BAT`: uses the wall Ex.
- Problem 10 (barotropic with walls): `initial_conditions.cc`, and the wall switch in `boundary_conditions.cc`,
  `centpack_2d_SD2.cc` (walls without the GEM flux function) and `evolution_inertia.cc`.

**Tests (2026-12-01).**
- `regress_de0` and `regress_de02`: bit-identical (the changes are inside pe_on, or problem 10).
- Problem 10, N = 64, 4 ranks, t = 5: total energy constant to all 13 printed digits; EFB_CHECK per cell 3e-16;
  max|B_z| 1.8e-14 at t = 1 and 1.7e-13 at t = 5 (wall rows; interior 7e-15), at round-off, against the abort at
  t = 0.59 before; min p_i at t = 5 equal to the periodic problem 5 run (0.4771405).
- d_e = 0 GEM energy check (`gem1x_de0_pe_s10a`, 10 ranks, t = 5): total energy constant to all printed digits;
  EFB_CHECK per cell max 1.75e-11, as before §10.1a; min p_i 0.0748. (mpirun reported a network error at shutdown,
  after all output was written.)

**Entropy through the walls (2026-12-03).** With F_s kept on the wall faces, electron entropy n s_e legitimately
crosses the conducting walls with the wall-face Hall current. This is a property of §10.1a, not a defect: the
current J_n at a wall face is what the field solver implies, and s_e is carried with it. The energy that entropy
carries (the enthalpy flux φF_s) is booked into the wall-row fluid energy e_f through Ref, as above. Formulation B
gives that row's e_f change to the ions, so the energy leaving with the electron entropy heats the ions there, and
the total energy stays exact. The entropy budget is therefore ΔS = Δsrc + Δwall, where Δwall = Σ_stages dt_em b_s
Σ Rq dA. Since x is periodic and the interior faces telescope, that sum is the net flux through the two walls. It is
printed as `PEWALL t … wall …` (cumulative). In the η_H = 1e-3, f_eH = 1 GEM run to t = 15, ΔS − Δsrc reaches 4.2e-7
in magnitude, changing sign with the wall current, and ΔS − Δsrc − Δwall stays ≤ 4.2e-12 (S ≈ 37). The earlier
GEM checks before §10.1a had J_n = F_s = 0 on the walls, so Δwall was zero there.

### 10.2 Tracer for battery-made B_z: design for review (2026-12-01)

**Why.** PE_BAT integrates the source −curl E_pe, but not what happens to the injected field afterwards. In GEM, the
integrated source is two to six times max|B′_z| (`docs/results/results.md`), so it does not measure the battery-made
field.

**Definition.** δB is a passive CT field (δBx on x-faces, δBy on y-faces, δBz in cells; δB′ = (1 − d_e²∇²)δB when
d_e > 0). It is evolved in the same EM sub-cycle and SSP-RK3 stages as B, by the tangent-linear induction operator
about the actual state, and sourced only by the battery:

    ∂_t δB′ = −curl δE − curl E_pe
    δE = −v × δB′ + (d_i/n)(δJ × B′ + J × δB′) + η δJ − η_H ∇²δJ,   δJ = curl δB

v, n, B, J and E_pe are the run's own stage values. δB does not feed back on the flow or on B, so it is passive. It
starts at zero.

**Meaning.** To first order in the battery, δB = B(with battery) − B(without), with the flow held as in the actual
run. It includes the transport, Hall coupling and dissipation of the battery-made field, but not its back-reaction.
It stays meaningful while |δB| ≪ |B| locally.

**Discretization.**
- Reuse `reconstruction_em` on δB′ and δJ.
- Use a linearized `electric_field`. The Hall term is bilinear, so its exact linear part is the symmetric difference
  [E(B + δ) − E(B − δ)]/2 with v, n frozen. Computing it explicitly is cheaper.
- Use `C_flux_em` with the actual run's local upwind speeds (passed in, not recomputed from δB), so the operator
  is linear in δB. A new argument carries the frozen speeds.
- Use the wall treatment of §10.1 and the Helmholtz solve for d_e > 0.
- Cost: about one extra EM right-hand side per stage, roughly doubling EM time.

**Switch and output.** `PE_TRACER=1` (environment), off by default. It writes `btr_files/btr_pNNN_FFF` (δB_z, cell)
with every output, beside `bat_files`. Off, nothing is allocated and the step is unchanged.

**Validation.**
- (i) Battery problem at t ≪ 1: δB_z equals the PE_BAT field, as PE_BAT matched B_z.
- (ii) Barotropic test: δB stays at round-off.
- (iii) Linearity: doubling E_pe doubles δB to round-off.
- (iv) A twin GEM run, the exact nonlinear check. Replace E_pe by its gradient part alone (no battery; a debug switch).
  Then B − B_twin is the full battery-made field, feedback included, and δB should match it while it is small.

The twin run is the cleaner answer to "how much B_z did the battery make". The tracer gives it within a single run
and shows where the battery-made field goes.
