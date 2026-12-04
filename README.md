# REGEN2d — REconnection and magnetoGENesis in 2D

REGEN2d is a 2.5D extended-MHD solver for two problems at the heart of
plasma astrophysics: how magnetic fields **reconnect** (Hall physics and
electron inertia break the frozen-in condition) and how they are
**generated** from nothing (the Biermann battery, from electron pressure
gradients not aligned with density gradients). Recently rebranded from IHMHD2d to REGEN2d.

It is built on CentPack, the central-scheme package of Balbás and Tadmor.
The magnetic field is advanced with constrained transport, which keeps
∇·B = 0 to round-off. The code runs in parallel with MPI, with the domain
split along x.

## Physics

The electric field is given by the generalized Ohm's law

$$\mathbf{E} = -\mathbf{v}\times\mathbf{B}' + \frac{d_i}{n}\,\mathbf{J}\times\mathbf{B}' - \frac{d_i}{n}\nabla p_e + \eta\,\mathbf{J} - \eta_H\nabla^2\mathbf{J}, \qquad \mathbf{B}' = \mathbf{B} - d_e^2\nabla^2\mathbf{B},$$

where d_i and d_e are the ion and electron inertial lengths, η is the resistivity and η_H the hyper-resistivity.
Electron inertia caps the whistler frequency at the electron cyclotron frequency ω_ce. The scheme conserves the
total energy exactly, including the electron kinetic energy ½d_e²|J|².

With d_e = 0 the code reduces to Hall MHD.

**Electron pressure** is on when `Te_Ti` > 0, which needs L = 9. The electron entropy s_e = p_e/n^γ is carried as
n s_e in component 8, so p_e = n^γ s_e. The −(d_i/n)∇p_e term gives the Biermann battery wherever ∇n and ∇p_e are
not parallel. Ohmic heating η|J|² goes to the electrons. The fraction f_eH of the hyper-resistive heating goes to
the electrons and the rest to the ions. Shock heating goes to the ions. The design is in
[docs/pe_design.md](docs/pe_design.md).

## Building

Requirements:

- an MPI C++ compiler (`mpicxx`) and `mpirun`,
- FFTW3, linked statically from `$(FFTW_DIR)/lib/libfftw3.a` (default `FFTW_DIR=/opt/homebrew/opt/fftw`).

Tested on macOS (Apple Silicon) with Apple clang 14 and MPICH.

```sh
make                                  # builds ./REGEN2d (and the alias ./IHMHD2d -> REGEN2d)
make FFTW_DIR=/path/to/fftw           # if FFTW is installed elsewhere
make test                             # unit tests and the d_e = 0 regression (NP=10 ranks by default)
tests/regress_v02.sh                  # electron pressure on, against the v0.2 binary (see Verification)
```

## Running

The executable reads a file named `input` from the current directory and writes its output there. The output
folders must exist before the run starts:

```sh
mkdir -p runs/gem_1x && cd runs/gem_1x
cp ../../samples/input_gem_1x input
mkdir -p b1_files b2_files b3_files mesh_files p_files rho_files t_files u1_files u2_files u3_files
mkdir -p pe_files                     # only with electron pressure (L = 9)
mpirun -np 10 ../../REGEN2d > run.log 2>&1
```

`tests/pe_input.py` writes an input file from key=value pairs, for example `problem=9 Te_Ti=1.0 di=0.02`.

Sample inputs in `samples/`:

| file | problem |
|---|---|
| `input_gem_1x` | GEM reconnection, d_e = 0.2, to t = 40 (10 ranks) |
| `input_gem_1x_de0` | GEM reconnection with d_e = 0, to t = 1 |
| `input_whistler` | linear whistler dispersion test, d_i = 0.5, d_e = 0.1 |
| `input_ot` | Orszag–Tang vortex, ideal MHD |

### Input file

The input file alternates between a label line and a value line. Only the order of the lines matters; the labels
are read and ignored.

| entry | meaning |
|---|---|
| `x_left`, `x_right`, `y_bottom`, `y_top` | domain |
| `J` | cells in x **per rank** (the total is J × number of ranks) |
| `K` | cells in y (total) |
| `L` | number of components: 8, or 9 with electron pressure (component 8 = n s_e) |
| `t_final`, `dt_out` | end time and output interval |
| `cfl`, `alpha` | CFL number and minmod3 limiter parameter |
| `par_count` | number of physics parameters that follow: 4 for ideal runs, 10 without electron pressure, 12 with it, 15 for problem 9 |
| `gamma` | ratio of specific heats |
| `problem` | 0 Orszag–Tang, 1 GEM reconnection, 2 linear whistler, 3 force-free resistive decay, 4 battery (analytic ∂_t B_z), 5 barotropic, 6 oblique linear waves, 7 Hall-consistency test field, 8 two-temperature Sod tubes, 9 battery at a shock, 10 barotropic with conducting walls |
| `eta`, `di` | resistivity, ion inertial length |
| `s_B`, `s_Bz` | scale factors (default 1) for the upwind dissipation in the CT electric field: E_z (B_x, B_y update) and E_x, E_y (B_z update) |
| `eta_H` | hyper-resistivity |
| `c_whistler` | removed; read but ignored (keep 0) |
| `d_e` | electron inertial length |
| `c_whistler_inertia` | capped whistler upwinding fraction, used only when d_e > 0 (default 0.5) |
| `Te_Ti` | parameters(10): initial T_e/T_i; > 0 switches electron pressure on (needs L = 9) |
| `f_eH` | parameters(11): electron share of the hyper-resistive heating (default 1); Ohmic heating always goes to the electrons |
| `a`, `k`, `control` | parameters(12)–(14), problem 9 only: outer density modulation, its wavenumber, 1 = modulation along x |

### Output

- `<var>_files/<var>_pNNN_FFF`: one file per rank (NNN) per output frame (FFF), for `rho`, `u1`–`u3`, `b1`–`b3`,
  `p` and, with electron pressure, `pe` (p_e). Each file holds J rows (x) by K columns (y).
- `t_files/`: the output times.
- `mesh_files/`: the cell centres (`x_pNNN` per rank, `y`).
- `energy_log.txt`: energy budget at every output.

Diagnostics are printed to stdout and don't change the solution:
- `EDRIFT=1` (environment): the total energy at every step (EDRIFT and ETOT17 lines).
- `PE_BAT=1` (environment, electron pressure on): the accumulated battery source, written to `bat_files/` (create
  the folder first).
- With electron pressure on, every step also prints a PE line (min p_i, min p_e, entropy budget) and a PEWALL line.

`tools/gem_load.py` loads a run directory in Python. `tools/gem_figures.py` and `tools/mirror_check.py` make the
GEM figures and the x → −x symmetry check.

## Verification

The full numbers are in [docs/results/results.md](docs/results/results.md).

- **d_e = 0 regression** (`tests/regress_de0.sh`, `make regress`): GEM 1x to t = 1 on 10 ranks is bit-identical to
  the reference in `tests/reference/` (the CentPackL MHD2d Hall MHD code), including all field files,
  `energy_log.txt` and the time steps.
- **Electron pressure off** (`tests/regress_de02.sh`): bit-identical to the v0.1 binary at d_e = 0.2.
- **Electron pressure on** (`tests/regress_v02.sh`): GEM, the shock battery (problem 9) and problem 10 are
  bit-identical to the v0.2 binary. `tests/test_pe_hall.sh` checks the Hall transport of the electron energy.
  The reference binaries and run folders are kept in the git-ignored `tests/local/` (or `$REGEN_REF`).
- **Electron-pressure benchmarks** (two-temperature shock tube, Ohmic heating partition, battery at a shock): see
  results.md and [docs/pe_benchmarks.md](docs/pe_benchmarks.md).
- **Unit tests** (`make test_helmholtz test_energy`): the Helmholtz solver with walls and the discrete energy
  identities hold to round-off on 1 and 4 ranks.
- **Resistive decay with electron inertia**: the decay-rate ratio converges to the theoretical 0.8 as N = 64, 128,
  256 (errors 1.7e-2, 1.9e-3, 1.7e-4). See [decay_ratio.png](docs/results/decay_ratio.png).
- **Whistler dispersion**: second-order convergence to the inertia-limited branch, with a maximum relative error of
  2.8e-3 at N = 400. See [whistler_dispersion.png](docs/results/whistler_dispersion.png).
- **GEM reconnection** (d_e = 0.2, η_H = 1e-4) at ½x, 1x and 2x resolution: total energy conserved to round-off (~1e-16 relative), and
  similar reconnected flux and peak rates (0.260, 0.294, 0.276). See
  [gem_energy_rate.png](docs/results/gem_energy_rate.png) and [gem_flux_mirror.png](docs/results/gem_flux_mirror.png),
  and results.md for the x → −x symmetry discussion.

## Repository layout

```
Makefile
src/main.cc
src/core/        CentPack core: scheme/ (central scheme, reconstruction, time step), arrays/, io/, mesh/, mpi/
src/fluid/       fluid fluxes and spectral radii
src/em/          constrained-transport EM flux, EM reconstruction, EM spectral radii
src/ohm/         Ohm's law (per-term headers in include/), hyper-resistivity, electron inertia (Helmholtz),
                 electron pressure
src/step/        the time step: Strang sequence, EM sub-cycle, energy exchange, diagnostics
src/problems/    initial conditions
include/         headers
samples/         example input files
tests/           unit tests, regression scripts and the d_e = 0 reference output
tools/           Python analysis scripts
docs/            design notes; docs/results/ holds the verification results and figures
```

The layout, and where each v0.2 file went, is described in [docs/regen_layout.md](docs/regen_layout.md).

## Known limitations

- Not yet validated against published GEM results with electron pressure.
- Slow magnetosonic waves show a k²-dependent error at high wavenumber (under investigation).
- The electron/ion heating split in GEM depends on resolution at small η_H
  (see results.md).
- No heat conduction or Nernst effect.
- Magnetogenesis is verified on benchmark problems; no application study yet.

## Author

Evan Daniels, M.S. Physics, California State University, Northridge (advisor: Dr. Jorge Balbás).

## License

CentPack is copyright (C) Jorge Balbás and Eitan Tadmor and is distributed for research and instructional use only;
its notice is in [src/core/disclaimer.cc](src/core/disclaimer.cc) and is printed at the start of every run.
The license for the rest of this code is to be decided.

---

DISCLAIMER: I’m not versed in coding standards and documentation conventions, so this README was written with help from generative AI (Claude, Anthropic).
