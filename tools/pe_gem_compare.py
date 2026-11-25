#!/usr/bin/env python3
"""pe_gem_compare.py PE_RUN REF_RUN -- GEM with electron pressure against the T_e/T_i = 0 run (docs/pe_design.md 7.6).

Prints:
  - reconnected flux dPhi at t = 10, 20, 30, 40, the peak rate and its time (both runs)
  - total-energy drift from the EDRIFT lines (both runs)
  - min p_i, min p_e over the run (PE lines)
  - battery: max over the box of the source |d_i grad n x grad p_e / n^2| per frame (from rho and pe files),
    max|Bz_pe - Bz_ref|, max|Bz| of each run, and the y-even part of Bz (Hall and battery Bz are both odd in x and in y
    under the GEM symmetry, so the even part only measures symmetry breaking; it cannot separate the battery)
  - u_y mirror error under x -> -x (both runs)
  - heating: Delta W_th (total), Delta W_e, Delta W_i = Delta W_th - Delta W_e, and cumulative Ohmic + Hyper (energy_log)
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run

def edrift(path):   # as gem_figures.edrift (that module needs matplotlib)
    t, e = [], []
    for line in open(os.path.join(path, "run.log"), errors="ignore"):
        if line.startswith("EDRIFT"):
            w = line.split(); d = dict(zip(w[1::2], w[2::2]))
            t.append(float(d["t"])); e.append(float(d["Etot"]))
    if not t:
        return None
    t, e = np.array(t), np.array(e)
    return t, (e - e[0]) / abs(e[0])

def mirror_u2(path):   # as gem_figures.mirror_u2
    r = Run(path); e = np.full(len(r.t), np.nan)
    for k in range(len(r.t)):
        u = r.field("u2", k); m = np.abs(u).max()
        if m > 0:
            e[k] = np.abs(u - u[::-1]).max() / m
    return r.t, e

G = 1.666666667
pe_path, ref_path = sys.argv[1], sys.argv[2]
A, B = Run(pe_path), Run(ref_path)
n = len(A.t)
tB = {round(t, 6): i for i, t in enumerate(B.t)}

def flux_summary(r, label):
    d = r.phi(); rate = np.gradient(d, r.t)
    s = " ".join(f"{d[r.frame(t)]:.3f}" if r.has(t) else "-" for t in (10, 20, 30, 40))
    i = int(np.argmax(rate[r.t <= 40.0 + 1e-9]))
    print(f"  {label:6s} dPhi(10/20/30/40) {s}   peak rate {rate[i]:.3f} at t = {r.t[i]:.1f}")
    print(f"  {label:6s} last frame t = {r.t[-1]:g}")

print("== reconnected flux")
flux_summary(A, "pe"); flux_summary(B, "ref")

print("== total energy drift (EDRIFT, relative)")
for p, lab in ((pe_path, "pe"), (ref_path, "ref")):
    e = edrift(p)
    print(f"  {lab:6s} " + ("no EDRIFT lines" if e is None else f"max |drift| {np.abs(e[1][e[0] <= 40.0 + 1e-9]).max():.2e}"))

print("== pressures (PE lines)")
mpi, mpe = [], []
for line in open(os.path.join(pe_path, "run.log"), errors="ignore"):
    if line.startswith("PE t"):
        w = line.split(); mpi.append(float(w[4])); mpe.append(float(w[6]))
print(f"  min p_i {min(mpi):.4e}   min p_e {min(mpe):.4e}   (initial {mpi[0]:.4e}, {mpe[0]:.4e})")

print("== battery and Bz, per 5 time units")
di = 1.0
print("   t     max|battery src|  max|Bz_pe|   max|Bz_ref|  max|Bz_pe-Bz_ref|  y-even Bz/max (pe, ref)")
for t in np.arange(0, 40.01, 5.0):
    if not A.has(t) or round(t, 6) not in tB:
        continue
    i, j = A.frame(t), tB[round(t, 6)]
    rho, pe = A.field("rho", i), A.field("pe", i)
    gnx, gny = np.gradient(rho, A.dx, A.dy); gpx, gpy = np.gradient(pe, A.dx, A.dy)
    src = np.abs(di * (gnx * gpy - gny * gpx) / rho ** 2).max()
    ba, bb = A.field("b3", i), B.field("b3", j)
    ev = lambda b: np.abs(0.5 * (b + b[:, ::-1])).max() / max(np.abs(b).max(), 1e-300)
    print(f"  {t:4.0f}   {src:12.4e}   {np.abs(ba).max():10.4e}  {np.abs(bb).max():10.4e}  {np.abs(ba - bb).max():14.4e}"
          f"     {ev(ba):.1e}, {ev(bb):.1e}")

print("== u_y mirror error under x -> -x")
for p, lab in ((pe_path, "pe"), (ref_path, "ref")):
    t, e = mirror_u2(p)
    s = "  ".join(f"t={tt:g}: {e[np.argmin(np.abs(t - tt))]:.1e}" if np.abs(t - tt).min() < 1e-6 else f"t={tt:g}: -" for tt in (20, 25, 30, 35, 40))
    print(f"  {lab:6s} {s}")

# NEW (2026-11-24): T_e/T_i = p_e/(p - p_e) maximum and its location, W_e and W_i every 5 time units
print("== max T_e/T_i per 5 time units (p_i = p - p_e) and where")
X, Y = np.meshgrid(A.x, A.y, indexing="ij")
tmax = (-1.0, 0, 0, 0)
for t in np.arange(0, A.t[-1] + 1e-9, 5.0):
    if not A.has(t):
        continue
    i = A.frame(t); pe = A.field("pe", i); pi = A.field("p", i) - pe
    r = pe / pi; m = np.unravel_index(np.argmax(r), r.shape)
    print(f"  t {t:4.0f}  max T_e/T_i {r[m]:9.3f} at (x, y) = ({X[m]:+.2f}, {Y[m]:+.2f})   min p_i {pi.min():.3e}")
    if r[m] > tmax[0]: tmax = (r[m], t, X[m], Y[m])
print(f"  overall (frames every 5) max T_e/T_i {tmax[0]:.3f} at t = {tmax[1]:g}, (x, y) = ({tmax[2]:+.2f}, {tmax[3]:+.2f})")

print("== W_e, W_i (W_i = W_th - W_e) per 5 time units")
ea0 = A.energy_log(); pl0 = np.loadtxt(os.path.join(pe_path, "pe_log.txt"), ndmin=2)
for t in np.arange(0, A.t[-1] + 1e-9, 5.0):
    if np.abs(ea0["t"] - t).min() > 1e-6 or np.abs(pl0[:, 0] - t).min() > 1e-6:
        continue
    ia = int(np.argmin(np.abs(ea0["t"] - t))); ip = int(np.argmin(np.abs(pl0[:, 0] - t)))
    print(f"  t {t:4.0f}  W_e {pl0[ip, 1]:.4e}  W_i {ea0['W_th'][ia] - pl0[ip, 1]:.4e}  W_th {ea0['W_th'][ia]:.4e}")

print("== heating partition (box integrals, change from t = 0)")
ea, eb = A.energy_log(), B.energy_log()
pl = np.loadtxt(os.path.join(pe_path, "pe_log.txt"), ndmin=2)
for t in (10, 20, 30, 40):
    if np.abs(ea['t'] - t).min() > 1e-6:
        continue
    ia = int(np.argmin(np.abs(ea["t"] - t))); ib = int(np.argmin(np.abs(eb["t"] - t)))
    ip = int(np.argmin(np.abs(pl[:, 0] - t)))
    dth = ea["W_th"][ia] - ea["W_th"][0]; dwe = pl[ip, 1] - pl[0, 1]
    oh = ea["Ohmic"][ia] + ea["Hyper"][ia]
    print(f"  t {t:2d}  pe: dW_th {dth:+.4e}  dW_e {dwe:+.4e}  dW_i {dth - dwe:+.4e}  Ohmic+Hyper {oh:.4e}"
          f"   | ref: dW_th {eb['W_th'][ib] - eb['W_th'][0]:+.4e}  Ohmic+Hyper {eb['Ohmic'][ib] + eb['Hyper'][ib]:.4e}")
