#!/usr/bin/env python3
"""pe_input.py OUT key=value ... -- write a CentPack input file for the electron-pressure tests (docs/pe_design.md 7).
Keys (defaults in DEF): x0 x1 y0 y1 J K L tf dt cfl alpha gamma problem eta di sB sBz etaH cw de cwi Te_Ti f_e a ky ctrl np.
par_count is 12 unless par=10 is given (then Te_Ti and f_e are left out); par=15 adds a, ky, ctrl (problem 9). Slot 11 (key f_e) is f_eH since 2026-11-29."""
import math, sys
TWO_PI = 2 * math.pi
DEF = dict(x0=0.0, x1=TWO_PI, y0=0.0, y1=TWO_PI, J=32, K=32, L=9, tf=0.02, dt=0.01, cfl=0.35, alpha=1.3,
           gamma=1.666666667, problem=4, eta=0.0, di=1.0, sB=1, sBz=1, etaH=0.0, cw=0, de=0.0, cwi=0.5,
           Te_Ti=1.0, f_e=1.0, par=12, a=0.0, ky=4.0, ctrl=0.0)
v = dict(DEF)
for a in sys.argv[2:]:
    k, val = a.split("=", 1)
    v[k] = type(DEF[k])(float(val)) if isinstance(DEF[k], (int, float)) else val
rows = [("x_left", v["x0"]), ("x_right", v["x1"]), ("y_bottom", v["y0"]), ("y_top", v["y1"]),
        ("J - number of cell in x-direction (per processor)", int(v["J"])),
        ("K - number of cells in y-direction (total)", int(v["K"])), ("L - components in system", int(v["L"])),
        ("t_final - simulation time", v["tf"]), ("dt_out - output interval", v["dt"]),
        ("cfl - cfl condition scale", v["cfl"]), ("alpha - minmod3 reconstruction parameter", v["alpha"]),
        ("par_count - number of parameters in parameters array", int(v["par"])),
        ("gamma", v["gamma"]), ("problem - 4 battery, 5 barotropic, 6 oblique waves, 8 Sod tube, 9 shock battery, 10 barotropic with walls", int(v["problem"])),
        ("eta", v["eta"]), ("di", v["di"]), ("s_B", v["sB"]), ("s_Bz", v["sBz"]), ("eta_H", v["etaH"]),
        ("c_whistler - REMOVED, read but ignored (keep 0)", v["cw"]), ("d_e", v["de"]),
        ("c_whistler_inertia", v["cwi"])]
if int(v["par"]) > 10:
    rows += [("Te_Ti - initial T_e/T_i, 0 = electron pressure off (L = 8)", v["Te_Ti"]),
             # ORIGINAL (pre-2026-11-29): ("f_e - share of eta, eta_H heating to electrons", v["f_e"])]
             ("f_eH - share of eta_H heating to electrons (Ohmic: all to electrons)", v["f_e"])]   # NEW (2026-11-29)
# NEW (2026-12-01): par=15 adds the problem 9 slots (benchmark C): modulation amplitude, wavenumber, control switch
if int(v["par"]) > 12:
    rows += [("a - problem 9 outer density modulation", v["a"]), ("k - problem 9 modulation wavenumber (y box 2 pi/k)", v["ky"]),
             ("control - problem 9: 1 = modulation along x", v["ctrl"])]
with open(sys.argv[1], "w") as f:
    for name, val in rows:
        f.write(f"{name}\n{val!r}\n" if isinstance(val, float) else f"{name}\n{val}\n")
