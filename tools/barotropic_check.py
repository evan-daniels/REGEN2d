#!/usr/bin/env python3
"""barotropic_check.py RUN -- problem 5 (docs/pe_design.md 7.2). Per output frame: max|Bz| / (d_i max|grad n||grad p_e|/n^2 t)
(the battery scale) and max|s_e - s0|/s0, s_e = p_e/n^gamma, s0 = 0.3."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run
G = 1.666666667
r = Run(sys.argv[1])
worst = [0.0, 0.0]
for i, t in enumerate(r.t):
    n, pe, bz = r.field("rho", i), r.field("pe", i), r.field("b3", i)
    s = pe / n ** G
    ds = np.abs(s - 0.3).max() / 0.3
    if t > 0:
        gn = np.hypot(*np.gradient(n, r.dx, r.dy)); gp = np.hypot(*np.gradient(pe, r.dx, r.dy))
        scale = (gn * gp / n ** 2).max() * t
        rb = np.abs(bz).max() / scale
    else:
        rb = np.abs(bz).max()
    worst = [max(worst[0], rb if t > 0 else 0.0), max(worst[1], ds)]
    print(f"t {t:7.3f}  max|Bz|/battery scale {rb:.3e}  max|s_e - s0|/s0 {ds:.3e}  max|v| {np.hypot(r.field('u1', i), r.field('u2', i)).max():.3e}")
print(f"worst: Bz ratio {worst[0]:.3e} (require <= 1e-12)  s_e {worst[1]:.3e}")
