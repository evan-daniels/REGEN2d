# REGEN2d: source layout proposal

Status: Phase 1 design for review, 2026-12-03, branch `regen` from main `cacb6d5` (tag v0.2). No code has moved.

Goal: restructure IHMHD2d (through v0.2) into REGEN2d without changing any result. Every phase must reproduce v0.2 bit
for bit.

## 1. Proposed tree

```
Makefile
src/
  main.cc
  core/                     CentPack central scheme, physics-agnostic
    scheme/                 centpack_2d_SD2.cc (driver), reconstruction_2d_SD2.cc, C_flux_2d_SD2.cc,
                            Hx_flux_2d_SD2.cc, Hy_flux_2d_SD2.cc, minmod3.cc, time_step_2d.cc, end_of_step_2d_SD2.cc
    arrays/                 doublearray{1,2,3,4}d.cc
    io/                     read_in_2d.cc, run_info_2d.cc, writeout.cc, write_mesh.cc
    mesh/                   mesh.cc
    mpi/                    boundary_conditions.cc (halo exchange + y walls; see 4.3)
    disclaimer.cc
  fluid/                    fluid side of the split step
    flux_x.cc, flux_y.cc, spectral_radii.cc
  em/                       EM sub-cycle machinery (CT lattice), independent of which Ohm terms are on
    ct_flux.cc              C_flux_em: upwinded edge E, CT increments, wall zeroing (from C_flux_em.cc)
    em_reconstruction.cc    reconstruction_em.cc
    spectral_radii_em.cc
  ohm/                      one file per term of Ohm's law (see 3)
    ohm_law.h               E = sum of the terms, in the v0.2 evaluation order
    ideal.h                 -v x B'
    hall.h                  d_i J x B' / n
    resistivity.h / .cc     eta J
    hyper_resistivity.cc    -eta_H lap J (hyper_em, pe_hyper_flux_div)
    electron_inertia.cc     B' = (1 - d_e^2 lap) B: Helmholtz solve/apply with walls (helmholtz_walls.cc)
    electron_pressure.cc    E_pe, Hall transport of n s_e, battery, wall rules (electron_pressure.cc)
  step/                     split of evolution_inertia.cc (see 2)
    step_state.h            persistent state (today's function statics) and per-step arrays
    step_sequence.cc        evolution_2d_SD2: Strang sequence EM half, fluid RK2, EM half; diagnostics calls
    em_subcycle.cc          em_rhs, em_stage, em_subcycle, freeze_fluid, compute_J
    energy_exchange.cc      Formulation B: efb_* booking, keep/restore/apply e_f, efl_rhs, efb_stress
    diagnostics.cc          EDRIFT / ETOT17, PE / PEWALL lines, EFB_CHECK, PE_HALL_TEST entry
  problems/                 initial conditions, one file per problem
    problems.cc             dispatch on parameters(3) = problem; shared p_e split
    p00_orszag_tang.cc, p01_gem.cc, p02_whistler.cc, p03_force_free_decay.cc, p04_battery.cc,
    p05_barotropic.cc (also 10, walls), p06_oblique_waves.cc, p07_*.cc, p08_sod_tubes.cc (8 and 9, Sod and
    battery-at-shock)
include/                    headers mirror src/ (core/, em/, ohm/, step/, problems/); centpack_2d_SD2.h stays the
                            class declaration
tests/                      as now + tests/local/ (section 5)
tools/                      unchanged (Python analysis)
docs/                       pe_design.md, pe_benchmarks.md, regen_layout.md, results/
samples/                    unchanged
```

`writeout.cc`, `write_mesh.cc` and `mesh.cc` sit under `src/physics/` today, but they contain no physics, so they
move to `core/`.

## 2. Splitting evolution_inertia.cc (1113 lines)

Today the file is one function, `CENTPACK::evolution_2d_SD2`, with 41 lambdas (some nested) that capture its locals and
23 `static` declarations holding about 90 persistent arrays, pointers and counters. Splitting it into files therefore needs:

1. **A state object.** `struct StepState` (step/step_state.h) holds what is today function-static or local and shared
   between lambdas: EM arrays, frozen fluid states, Formulation B arrays (Ekeep, Et0, eQ, eDH, eHf, eHq0, …), the
   electron-pressure arrays, counters (`pe_src_cum`, `pe_wall_cum`, `t_ed`, `n_ed`, …) and flags. It is created once,
   on the first call, as the statics are now.
2. **Member functions.** Each lambda becomes a function taking `StepState&` (or a member of a small class), with the
   body unchanged statement for statement. Lambdas that are only used inside one group stay lambdas inside the new
   function.
3. **Order.** `step_sequence.cc` keeps the call sequence exactly as it is (lines 960–1113 today).

Bit-identity: a split that moves statements but doesn't edit them keeps the floating-point results. The compiler
flags stay `-std=c++11 -O3`, with no `-ffast-math`. FMA contraction (`-ffp-contract=on`, the clang default) acts only
within one source expression, so moving whole statements between functions doesn't change it.

## 3. One file per Ohm's-law term: the bit-identity constraint

The terms are summed inside one expression today, e.g. `electric_field.cc`:

```
E_N(j,k,0) = -(vy*Bz - vz*By) + eta*Jx + di*(Jy*Bz - Jz*By)/rho_eff;
```

C_flux_em.cc likewise adds the hyper-resistive term, and the capped-whistler upwind speed is part of the Hall
term's numerics.

If each term became a function returning a double, the sum would be built from separate values. Clang may then fuse
a multiply into an add differently (FMA within one expression versus across returned values), and the bits can
change.

Proposal:
- Each term lives in its own header (`ohm/ideal.h`, `ohm/hall.h`, `ohm/resistivity.h`, …) as an expression macro or
  a force-inlined function with the identical expression.
- `ohm/ohm_law.h` composes them in the v0.2 order, so the compiler still sees one expression.
- The regressions decide. If any term split changes bits, that term stays in the composed expression, with a
  comment, and I report it. I won't turn off contraction (`-ffp-contract=off`), because that would itself change
  results relative to v0.2.

Terms that already live in their own routines (hyper-resistivity, Helmholtz, electron pressure) move as whole
functions, so that risk doesn't apply to them.

## 4. Old path → new path

`R` = pure rename (`git mv`, include path edits only). `S` = needs code splitting (Phase 3). `D` = proposed to stage
for deletion (unused; needs your approval, not part of Phase 2).

| old | new | kind |
|---|---|---|
| src/main.cc | src/main.cc | — |
| src/core/centpack_2d_SD2.cc | src/core/scheme/centpack_2d_SD2.cc | R (it also holds the energy log and the initial p_e split, which stay for now) |
| src/core/reconstruction_2d_SD2.cc | src/core/scheme/reconstruction_2d_SD2.cc | R |
| src/core/C_flux_2d_SD2.cc | src/core/scheme/C_flux_2d_SD2.cc | R |
| src/core/Hx_flux_2d_SD2.cc, Hy_flux_2d_SD2.cc | src/core/scheme/ | R |
| src/core/minmod3.cc | src/core/scheme/minmod3.cc | R |
| src/core/time_step_2d.cc | src/core/scheme/time_step_2d.cc | R |
| src/core/end_of_step_2d_SD2.cc | src/core/scheme/end_of_step_2d_SD2.cc | R |
| src/core/doublearray{1,2,3,4}d.cc | src/core/arrays/ | R |
| src/core/read_in_2d.cc, run_info_2d.cc | src/core/io/ | R |
| src/core/disclaimer.cc | src/core/disclaimer.cc | — |
| src/physics/writeout.cc, write_mesh.cc | src/core/io/ | R |
| src/physics/mesh.cc | src/core/mesh/mesh.cc | R |
| src/physics/boundary_conditions.cc | src/core/mpi/boundary_conditions.cc | R (it mixes MPI halo and wall physics; a later split is optional, not proposed now) |
| src/physics/flux_x.cc, flux_y.cc, spectral_radii.cc | src/fluid/ | R |
| src/physics/C_flux_em.cc | src/em/ct_flux.cc + src/ohm/hyper_resistivity.cc (hyper_em) | R, then S |
| src/physics/reconstruction_em.cc | src/em/em_reconstruction.cc | R |
| src/physics/spectral_radii_em.cc | src/em/spectral_radii_em.cc | R |
| src/physics/electric_field.cc | src/ohm/ohm_law.cc + ideal.h, hall.h, resistivity.h | R, then S (section 3) |
| src/physics/helmholtz_walls.cc | src/ohm/electron_inertia.cc | R |
| src/physics/electron_pressure.cc | src/ohm/electron_pressure.cc (pe_hyper_flux_div → hyper_resistivity.cc; pe_heat_cell stays) | R, then S |
| src/physics/resistivity.cc | (resistivity_step, hall_step: never called) | D |
| src/physics/evolution_inertia.cc | src/step/{step_sequence, em_subcycle, energy_exchange, diagnostics}.cc + step_state.h | R, then S (section 2) |
| src/physics/initial_conditions.cc | src/problems/problems.cc + one file per problem | R, then S |
| include/centpack_2d_SD2.h | include/centpack_2d_SD2.h (class declaration; new headers per directory added in Phase 3) | — |
| include/centpack_1d_SD2.h, centpack_2d_FD2.h | include/core/legacy/ | R (still included by CentPack files under `#if` guards; not deleted) |
| include/arrays.h, doublearray*.h | include/core/arrays/ | R |
| tests/*, tools/*, samples/*, docs/* | unchanged | — |

Phase 2 renames every R row and splits nothing. Phase 3 does the S rows, one commit per file.
- **Dead code.** `pe_edge_field` and the commented `C_flux_2d_SD2` calls are referenced only in ORIGINAL comments,
  and they stay.
- **Header moves.** Phase 2 can either keep all headers in `include/` with `-Iinclude` unchanged, or move them and
  add `-I` paths. I propose keeping them flat in Phase 2, which is the smallest edit, and moving them per directory
  in Phase 3 together with the splits.

## 5. Build system

- **Makefile** (keep make; no CMake: one target, few dependencies):
  - `CORE = $(wildcard src/core/*/*.cc src/core/*.cc)`, `SRC = $(CORE) $(wildcard src/fluid/*.cc src/em/*.cc
    src/ohm/*.cc src/step/*.cc src/problems/*.cc) src/main.cc`.
  - `-Iinclude` plus `-Iinclude/<dir>` once headers move.
  - Binary target `REGEN2d`, with `IHMHD2d` kept as a symlink or alias target until the scripts are updated (section
    7).
  - Unit-test rules point to the new paths of `helmholtz_walls.cc` and `boundary_conditions.cc`.
  - `clean` updated.
- **Order of compilation and linking.** It doesn't change results. One translation unit per file as now, and no
  link-time optimization.
- **.gitignore**: `REGEN2d`, `tests/local/`.

## 6. Regression references and run directories

Today, untracked and listed in `.git/info/exclude`: `tests/IHMHD2d_v01` (v0.1 binary), `tests/IHMHD2d_v01_p6` (not
referenced by any script) and `tests/run_de02/` (scratch run directory).

Proposal:
- A local, ignored directory `tests/local/` (rule committed in `.gitignore`):
  - `tests/local/bin/IHMHD2d_v01` — built from b8f3e3d, as now;
  - `tests/local/bin/IHMHD2d_v02` — new, built from cacb6d5, the reference for every phase of this restructuring
    with electron pressure on;
  - `tests/local/runs/` — the scratch run directories.
- The scripts find them through `REGEN_REF="${REGEN_REF:-$T/local}"`, with a clear message and the build recipe when
  a binary is missing (as regress_de02.sh does today).
- `tests/reference/` (the committed MHD2d output for regress_de0) stays as it is.
- **Needed for this restructuring:** a v0.2 regression with electron pressure on. regress_de0 and regress_de02 run
  with electron pressure off, and test_pe_hall checks the Hall transport but not a full run. I propose a new
  `tests/regress_v02.sh` that compares, bit for bit against `IHMHD2d_v02`:
  - a short GEM with electron pressure on (problem 1, Te_Ti = 0.2, t = 1, `EDRIFT=1 PE_BAT=1`);
  - problem 9 (battery at a shock) at 400 × 64;
  - problem 10 (walls, barotropic) to t = 1.

  It would be added and validated on main's tree before Phase 2, so it is the fourth check after every commit.
- Moving the binaries and changing the scripts both need your approval (you asked for the scripts to stay unchanged
  for now). I'd do it as a separate commit before Phase 2.

## 7. Naming

| item | now | proposed |
|---|---|---|
| repository directory | ~/Research/IHMHD2d | ~/Research/REGEN2d (rename the directory after the branch is merged; or keep the path and rename only the project) |
| binary | `IHMHD2d` | `REGEN2d` |
| stdout prefix in messages | `IHMHD2d: …` (11 printf calls in evolution_inertia.cc) | `REGEN2d: …` |
| comments, docstrings | "IHMHD2d" in run_info_2d.cc, centpack_2d_SD2.h, gem_load.py, gem_figures.py, Makefile header, pe_design.md title | "REGEN2d"; historical references (v0.1, v0.2, `IHMHD2d_v01`) keep the old name |
| class `CENTPACK`, files `centpack_2d_SD2.*` | — | unchanged (CentPack's own names, under its notice) |
| reference binaries | `IHMHD2d_v01`, (new) `IHMHD2d_v02` | unchanged: they are builds of IHMHD2d |

Changing the stdout prefix changes `run.log` text but not the solution. regress_de02 compares only the dt/EM/EDRIFT
lines, so it is unaffected. I'd still make the rename its own commit, after Phase 3.

## 8. Phase checks

After every Phase 2 and Phase 3 commit:
- `tests/regress_de0.sh`, `tests/regress_de02.sh`, `tests/test_pe_hall.sh` (as requested);
- if approved, `tests/regress_v02.sh` (section 6).

Any difference stops the work and I report.
