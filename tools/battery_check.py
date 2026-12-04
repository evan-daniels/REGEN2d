#!/usr/bin/env python3
"""battery_check.py RUN [RUN ...] -- problem 4 (docs/pe_design.md 7.3).
Rate from the frames at t1 and t2 = 2 t1 (Richardson, removes the O(t^2) term): rate = (4 Bz(t1) - Bz(t2))/(2 t1),
against d_t Bz = -d_i a b T0 sin x sin y / (1 + a cos x) at the cell centres (a = b = 0.2, T0 = 0.1, d_i from input).
Prints L_inf and L2 relative errors per run and the observed order between successive runs."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run

def di_of(path):
    lines = open(os.path.join(path, "input")).read().split("\n")
    return float(lines[lines.index("di") + 1])

prev = None
for path in sys.argv[1:]:
    r = Run(path)
    i1, i2 = r.frame(r.t[1]), r.frame(r.t[2])
    t1, t2 = r.t[i1], r.t[i2]
    assert abs(t2 - 2 * t1) < 1e-9 * t2, (t1, t2)
    bz1, bz2 = r.field("b3", i1), r.field("b3", i2)
    rate = (4 * bz1 - bz2) / (2 * t1)
    X, Y = np.meshgrid(r.x, r.y, indexing="ij")
    a = b = 0.2; T0 = 0.1
    exact = -di_of(path) * a * b * T0 * np.sin(X) * np.sin(Y) / (1 + a * np.cos(X))
    einf = np.abs(rate - exact).max() / np.abs(exact).max()
    e2 = np.sqrt(((rate - exact) ** 2).mean() / (exact ** 2).mean())
    line = f"{path}: N = {len(r.x)}x{len(r.y)}  t1 = {t1:.4g}  Linf {einf:.3e}  L2 {e2:.3e}"
    if prev is not None:
        line += f"  order Linf {np.log2(prev[0] / einf):.2f}  L2 {np.log2(prev[1] / e2):.2f}"
    print(line)
    prev = (einf, e2)
