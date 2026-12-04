#!/usr/bin/env python3
"""pe_benchmarks.py -- analysis for the electron-pressure benchmarks (docs/pe_benchmarks.md).

    pe_benchmarks.py B RUN...        Ohmic heating partition (problem 3): box-averaged dp_e, dp_i against the closed forms
    pe_benchmarks.py A RUN...        two-temperature shock tube (problem 8): errors against riemann_exact
    pe_benchmarks.py C RUN...        battery at a shock (problem 9): B_z, its k_y amplitude, the PE_BAT field

Each RUN is a run directory (input, *_files, run.log). Parameters are read from its input file.
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run          # noqa: E402
import riemann_exact as rx        # noqa: E402

SLOTS = ["gamma", "problem", "eta", "di", "sB", "sBz", "etaH", "cw", "de", "cwi", "Te_Ti", "f_eH", "a", "ky", "ctrl"]


def read_input(d):
    v = [l.strip() for l in open(os.path.join(d, "input"))]
    vals = v[1::2]
    keys = ["x0", "x1", "y0", "y1", "J", "K", "L", "tf", "dt", "cfl", "alpha", "par"]
    p = {k: float(x) for k, x in zip(keys, vals)}
    for k, x in zip(SLOTS, vals[len(keys):len(keys) + int(p["par"])]):
        p[k] = float(x)
    return p


def edrift(d):
    """Number of distinct Etot values in the EDRIFT lines (1 = total energy exact to the printed digits) and min p_i."""
    et, mpi = set(), np.inf
    for l in open(os.path.join(d, "run.log")):
        if l.startswith("EDRIFT"):
            et.add(l.split()[-1])
        elif l.startswith("PE t"):
            mpi = min(mpi, float(l.split()[4]))
    return len(et), mpi


def order(e1, e2, r=2.0):
    return np.log(e1/e2)/np.log(r) if e1 > 0 and e2 > 0 else np.nan


# ------------------------------------------------------------------------------------------------------------- B
def bench_B(runs):
    rows = []
    for d in runs:
        P = read_input(d); R = Run(d); g = P["gamma"]
        n = len(R.t) - 1; t = R.t[n]
        eta, etaH, de, fe = P["eta"], P["etaH"], P["de"], P.get("f_eH", 1.0)
        lam = (eta + etaH)/(1.0 + de*de)
        fac = (1.0 - np.exp(-2.0*lam*t))/(2.0*lam) if lam > 0 else t
        dpe_x = (g - 1.0)*(eta + fe*etaH)*fac
        dp_x = (g - 1.0)*(eta + etaH)*fac
        pe0, pe1 = R.field("pe", 0), R.field("pe", n)
        p0, p1 = R.field("p", 0), R.field("p", n)
        dpe, dp = pe1.mean() - pe0.mean(), p1.mean() - p0.mean()
        dpi, dpi_x = dp - dpe, dp_x - dpe_x
        rel = lambda a, b: abs(a - b)/abs(b) if b != 0 else abs(a - b)
        s = pe1/R.field("rho", n)**g; s0 = pe0/R.field("rho", 0)**g
        ne, mpi = edrift(d)
        rows.append(dict(name=os.path.basename(d.rstrip("/")), N=int(P["K"]), t=t, dpe=dpe, dpe_x=dpe_x, epe=rel(dpe, dpe_x),
                         dpi=dpi, dpi_x=dpi_x, epi=rel(dpi, dpi_x), var_pe=np.ptp(pe1)/pe1.mean(),
                         var_pi=np.ptp(p1 - pe1)/(p1 - pe1).mean(), var_s=np.ptp(s)/s.mean(), ds=abs(s - s0).max()/s0.mean(), ne=ne, pe_drift=abs(pe1.mean() - pe0.mean())/pe0.mean()))
    print(f"{'run':28s} {'t':>7s} {'dp_e':>11s} {'closed':>11s} {'rel err':>8s} {'dp_i':>11s} {'closed':>11s} {'rel err':>8s}"
          f" {'ptp p_e':>8s} {'ptp p_i':>8s} {'ptp s_e':>8s} {'max ds_e':>8s} Etot")
    for r in rows:
        print(f"{r['name']:28s} {r['t']:7.4f} {r['dpe']:+.4e} {r['dpe_x']:+.4e} {r['epe']:8.1e} {r['dpi']:+.4e} {r['dpi_x']:+.4e}"
              f" {r['epi']:8.1e} {r['var_pe']:8.1e} {r['var_pi']:8.1e} {r['var_s']:8.1e} {r['ds']:8.1e} {'exact' if r['ne'] == 1 else str(r['ne']) + ' values'}")
    # convergence: same case name apart from _N<n>
    by = {}
    for r in rows:
        by.setdefault(re.sub(r"_N\d+$", "", r["name"]), {})[r["N"]] = r
    # f_eH linearity: f_eH does not touch the field, so dp_e(f) = dp_e(0) + f (dp_e(1) - dp_e(0)) exactly up to round-off
    print("\nf_eH linearity (etaH_f* cases): |dp_e(f) - [dp_e(0) + f (dp_e(1) - dp_e(0))]| / dp_e(f)")
    lin = {}
    for r in rows:
        m = re.match(r"etaH_f([\d.]+)_(di\d+)_N(\d+)$", r["name"])
        if m:
            lin.setdefault((m.group(2), int(m.group(3))), {})[float(m.group(1))] = r["dpe"]
    for (di, N), m in sorted(lin.items()):
        if 0.0 in m and 1.0 in m:
            out = [f"f={f}: {abs(v - (m[0.0] + f*(m[1.0] - m[0.0])))/abs(v):.1e}" for f, v in sorted(m.items()) if f not in (0.0, 1.0)]
            print(f"  {di} N={N:4d}  " + "  ".join(out))
    print("\norders (dp_e, dp_i | ptp p_e, ptp p_i) between N and 2N:")
    for c, m in by.items():
        Ns = sorted(m)
        o = []
        for a, b in zip(Ns, Ns[1:]):
            o.append(f"{a}->{b}: {order(m[a]['epe'], m[b]['epe']):5.2f} {order(m[a]['epi'], m[b]['epi']):5.2f}"
                     f" | ptp {order(m[a]['var_pe'], m[b]['var_pe']):5.2f} {order(m[a]['var_pi'], m[b]['var_pi']):5.2f}")
        print(f"  {c:24s} " + "   ".join(o))


# ------------------------------------------------------------------------------------------------------------- A
def tube_exact(P, x, t):
    g = P["gamma"]; tt = P.get("Te_Ti", 1.0); fe = tt/(1.0 + tt)
    Win, Wout = (1.0, 0.0, 1.0), (0.125, 0.0, 0.1)
    s_in, s_out = fe*1.0/1.0**g, fe*0.1/0.125**g
    xl, xr = x[x < 1.0], x[x >= 1.0]
    L = rx.profile(Wout, Win, s_out, s_in, g, xl, 0.5, t)    # left tube: low | high at x = 0.5
    Rr = rx.profile(Win, Wout, s_in, s_out, g, xr, 1.5, t)   # right tube: high | low at x = 1.5
    return {k: np.concatenate([L[k], Rr[k]]) for k in L}


def bench_A(runs):
    rows = []
    for d in runs:
        P = read_input(d); R = Run(d); g = P["gamma"]
        n = len(R.t) - 1; t = R.t[n]; x = R.x
        rho, p, pe = (R.field(v, n).mean(axis=1) for v in ("rho", "p", "pe"))
        ex = tube_exact(P, x, t)
        dx = R.dx
        L1 = {k: np.sum(abs(num - ex[k]))*dx/np.sum(abs(ex[k]))/dx for k, num in (("rho", rho), ("p", p), ("pe", pe))}
        # post-shock plateau of the right tube (between the contact and the shock), central half
        ps, us = rx.solve((1.0, 0.0, 1.0), (0.125, 0.0, 0.1), g)
        cr = np.sqrt(g*0.1/0.125)
        S = cr*np.sqrt((g + 1)/(2*g)*ps/0.1 + (g - 1)/(2*g))
        xa, xb = 1.5 + us*t, 1.5 + S*t
        m = (x > xa + 0.25*(xb - xa)) & (x < xb - 0.25*(xb - xa))
        n2 = 0.125*(ps/0.1 + (g - 1)/(g + 1))/((g - 1)/(g + 1)*ps/0.1 + 1)
        tt = P.get("Te_Ti", 1.0); pe1 = tt/(1 + tt)*0.1
        pe_pred = pe1*(n2/0.125)**g
        pe_plat = pe[m].mean()
        Te_Ti_plat = (pe[m]/(p[m] - pe[m])).mean()
        # s_e smear at the right-tube contact: cells with s between 10 % and 90 % of the jump
        s = pe/rho**g
        s_in, s_out = tt/(1 + tt)*1.0, tt/(1 + tt)*0.1/0.125**g
        w = (x > 1.0) & (x < 2.0)
        f = (s[w] - s_in)/(s_out - s_in)
        width = np.sum((f > 0.1) & (f < 0.9))
        pi_min = (R.field("p", n) - R.field("pe", n)).min()
        ne, mpi = edrift(d)
        rows.append(dict(name=os.path.basename(d.rstrip("/")), N=len(x), L1=L1, plat=pe_plat, pred=pe_pred, tt=Te_Ti_plat,
                         width=width, pimin=pi_min, ne=ne))
    print(f"{'run':24s} {'cells':>5s} {'L1 rho':>8s} {'L1 p':>8s} {'L1 p_e':>8s} {'p_e plateau':>11s} {'adiabat':>9s} {'rel':>8s}"
          f" {'Te/Ti plat':>10s} {'s smear':>7s} {'min p_i':>9s} Etot")
    for r in rows:
        print(f"{r['name']:24s} {r['N']:5d} {r['L1']['rho']:8.2e} {r['L1']['p']:8.2e} {r['L1']['pe']:8.2e} {r['plat']:11.5e}"
              f" {r['pred']:9.5e} {abs(r['plat'] - r['pred'])/r['pred']:8.1e} {r['tt']:10.4f} {r['width']:7d} {r['pimin']:9.3e}"
              f" {'exact' if r['ne'] == 1 else str(r['ne']) + ' values'}")
    by = {}
    for r in rows:
        by.setdefault(re.sub(r"_N\d+$", "", r["name"]), {})[r["N"]] = r
    print("\nL1 orders (rho, p, p_e):")
    for c, m in by.items():
        Ns = sorted(m)
        print(f"  {c:20s} " + "   ".join(f"{a}->{b}: " + " ".join(f"{order(m[a]['L1'][k], m[b]['L1'][k]):5.2f}" for k in ("rho", "p", "pe"))
                                         for a, b in zip(Ns, Ns[1:])))


# ------------------------------------------------------------------------------------------------------------- C
def ky_amp(f, ny_mode=1):
    """Amplitude of the first y Fourier mode (the box is one wavelength), per x row; returns its max over x and its
    x-integral (L1 over x)."""
    F = np.fft.rfft(f, axis=1)
    a = 2.0*abs(F[:, ny_mode])/f.shape[1]
    return a.max(), a


def bench_C(runs):
    rows = []
    for d in runs:
        P = read_input(d); R = Run(d)
        n = len(R.t) - 1
        bz = R.field("b3", n)
        try:
            bat = R.field("bat", n)
        except (FileNotFoundError, OSError):
            bat = np.full_like(bz, np.nan)
        amax, a = ky_amp(bz)
        ne, mpi = edrift(d)
        rows.append(dict(name=os.path.basename(d.rstrip("/")), Nx=len(R.x), Ny=len(R.y), di=P["di"], a=P.get("a", 0.0),
                         ctrl=P.get("ctrl", 0.0), bz=abs(bz).max(), amax=amax, aint=a.sum()*R.dx, bat=np.nanmax(abs(bat)),
                         diff=np.nanmax(abs(bz - bat))/abs(bz).max() if abs(bz).max() > 0 else np.nan, ne=ne, mpi=mpi))
    print(f"{'run':30s} {'grid':>9s} {'d_i':>5s} {'a':>4s} {'ctrl':>4s} {'max|Bz|':>9s} {'k_y amp max':>11s} {'k_y amp int':>11s}"
          f" {'max|bat|':>9s} {'|Bz-bat|/|Bz|':>13s} {'min p_i':>9s} Etot")
    for r in rows:
        print(f"{r['name']:30s} {r['Nx']:4d}x{r['Ny']:<4d} {r['di']:5.2f} {r['a']:4.2f} {int(r['ctrl']):4d} {r['bz']:9.3e} {r['amax']:11.4e}"
              f" {r['aint']:11.4e} {r['bat']:9.3e} {r['diff']:13.3e} {r['mpi']:9.3e} {'exact' if r['ne'] == 1 else str(r['ne']) + ' values'}")
    return rows


if __name__ == "__main__":
    mode, runs = sys.argv[1], sys.argv[2:]
    {"A": bench_A, "B": bench_B, "C": bench_C}[mode](runs)
