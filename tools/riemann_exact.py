#!/usr/bin/env python3
"""riemann_exact.py -- exact Riemann solver for the ideal-gas Euler equations (Toro, ch. 4), with the electron
entropy s_e = p_e/n^gamma carried as a passive scalar (benchmark A, docs/pe_benchmarks.md).

Electrons are adiabatic in the model (shock heating goes to ions), so s_e is constant along particle paths: it takes the
left-state value left of the contact and the right-state value right of it, and p_e = s_e n^gamma everywhere.

    sample(WL, WR, gamma, xi)  ->  (rho, u, p, side)   at xi = (x - x0)/t, side = -1 left of the contact, +1 right
    solve(WL, WR, gamma)       ->  (p*, u*)
    profile(WL, WR, sL, sR, gamma, x, x0, t) -> dict(rho, u, p, pe, s)

W = (rho, u, p). Run as a script to print the Sod star state and a few sample points.
"""
import math

import numpy as np


def _f(p, rho, pk, ck, g):
    """Toro's pressure function f_K(p) and its derivative."""
    if p > pk:   # shock
        A = 2.0/((g + 1.0)*rho); B = (g - 1.0)/(g + 1.0)*pk
        q = math.sqrt(A/(p + B))
        return (p - pk)*q, q*(1.0 - 0.5*(p - pk)/(B + p))
    r = p/pk     # rarefaction
    return 2.0*ck/(g - 1.0)*(r**((g - 1.0)/(2.0*g)) - 1.0), 1.0/(rho*ck)*r**(-(g + 1.0)/(2.0*g))


def solve(WL, WR, g, tol=1e-14):
    rl, ul, pl = WL; rr, ur, pr = WR
    cl = math.sqrt(g*pl/rl); cr = math.sqrt(g*pr/rr)
    du = ur - ul
    p = max(tol, 0.5*(pl + pr) - 0.125*du*(rl + rr)*(cl + cr))   # PVRS guess
    for _ in range(100):
        fl, dl = _f(p, rl, pl, cl, g); fr, dr = _f(p, rr, pr, cr, g)
        pn = max(tol, p - (fl + fr + du)/(dl + dr))
        if abs(pn - p) <= tol*0.5*(pn + p):
            p = pn
            break
        p = pn
    fl, _ = _f(p, rl, pl, cl, g); fr, _ = _f(p, rr, pr, cr, g)
    return p, 0.5*(ul + ur) + 0.5*(fr - fl)


def sample(WL, WR, g, xi, star=None):
    rl, ul, pl = WL; rr, ur, pr = WR
    cl = math.sqrt(g*pl/rl); cr = math.sqrt(g*pr/rr)
    ps, us = star if star else solve(WL, WR, g)
    gm = (g - 1.0)/(g + 1.0)
    if xi <= us:   # left of the contact
        if ps > pl:   # left shock
            S = ul - cl*math.sqrt((g + 1.0)/(2.0*g)*ps/pl + (g - 1.0)/(2.0*g))
            if xi <= S:
                return rl, ul, pl, -1
            return rl*(ps/pl + gm)/(gm*ps/pl + 1.0), us, ps, -1
        sh = ul - cl; cs = cl*(ps/pl)**((g - 1.0)/(2.0*g)); st = us - cs
        if xi <= sh:
            return rl, ul, pl, -1
        if xi >= st:
            return rl*(ps/pl)**(1.0/g), us, ps, -1
        u = 2.0/(g + 1.0)*(cl + 0.5*(g - 1.0)*ul + xi); c = 2.0/(g + 1.0)*(cl + 0.5*(g - 1.0)*(ul - xi))
        r = rl*(c/cl)**(2.0/(g - 1.0))
        return r, u, pl*(c/cl)**(2.0*g/(g - 1.0)), -1
    if ps > pr:   # right shock
        S = ur + cr*math.sqrt((g + 1.0)/(2.0*g)*ps/pr + (g - 1.0)/(2.0*g))
        if xi >= S:
            return rr, ur, pr, 1
        return rr*(ps/pr + gm)/(gm*ps/pr + 1.0), us, ps, 1
    sh = ur + cr; cs = cr*(ps/pr)**((g - 1.0)/(2.0*g)); st = us + cs
    if xi >= sh:
        return rr, ur, pr, 1
    if xi <= st:
        return rr*(ps/pr)**(1.0/g), us, ps, 1
    u = 2.0/(g + 1.0)*(-cr + 0.5*(g - 1.0)*ur + xi); c = 2.0/(g + 1.0)*(cr - 0.5*(g - 1.0)*(ur - xi))
    r = rr*(c/cr)**(2.0/(g - 1.0))
    return r, u, pr*(c/cr)**(2.0*g/(g - 1.0)), 1


def profile(WL, WR, sL, sR, g, x, x0, t):
    """Exact solution on the points x for an interface at x0 at time t; s_e = sL / sR either side of the contact."""
    star = solve(WL, WR, g)
    out = {k: np.empty(len(x)) for k in ("rho", "u", "p", "pe", "s")}
    for i, xx in enumerate(np.asarray(x, float)):
        r, u, p, side = sample(WL, WR, g, (xx - x0)/t, star)
        s = sL if side < 0 else sR
        out["rho"][i], out["u"][i], out["p"][i], out["s"][i], out["pe"][i] = r, u, p, s, s*r**g
    return out


if __name__ == "__main__":
    g = 5.0/3.0
    WL, WR = (1.0, 0.0, 1.0), (0.125, 0.0, 0.1)
    ps, us = solve(WL, WR, g)
    print(f"Sod, gamma = 5/3: p* = {ps:.10f}  u* = {us:.10f}")
    for xi in (-1.5, -0.5, 0.0, 0.3, 0.8, 1.2, 2.0):
        r, u, p, side = sample(WL, WR, g, xi)
        print(f"  xi {xi:+.2f}: rho {r:.6f} u {u:.6f} p {p:.6f} side {side:+d}")
