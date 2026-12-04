#!/usr/bin/env python3
"""verification_figures.py -- verification figures for REGEN2d from existing run output (analysis only, no runs).

One PNG per test into docs/results/figures/ (300 dpi, one shared style):
  bench_A_shock_tube.png      Benchmark A, two-temperature shock tube (problem 8)
  bench_B_ohmic_partition.png Benchmark B, Ohmic / hyper-resistive heating partition (problem 3)
  bench_C_shock_battery.png   Benchmark C, battery at a shock (problem 9)
  battery_p4.png              battery with crossed gradients (problem 4): numerical against analytic d_t B_z
  barotropic_p5_p10.png       barotropic state (problems 5 and 10): no battery
  whistler_dispersion.png     whistler dispersion with electron inertia (problem 2)
The numbers each figure shows are printed to stdout.

Usage:  python tools/verification_figures.py [--pe DIR] [--whistler DIR] [--out DIR]
  --pe        root of the electron-pressure runs (default ~/Research/runs/pe; benchmarks under bench/A, B, C)
  --whistler  whistler runs and their dispersion fits (default ~/Research/runs/paper_1/validation/whistler_inertia)
  --out       output directory (default docs/results/figures next to this script's repository)
Needs numpy and matplotlib (mathtext only, no LaTeX installation).
"""
import argparse
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gem_load import Run                            # noqa: E402
import pe_benchmarks as pb                          # noqa: E402

# ------------------------------------------------------------------------------------------------------- style
plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9,
    "axes.titlesize": 9, "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "axes.linewidth": 0.7, "lines.linewidth": 1.1, "lines.markersize": 4, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "figure.dpi": 100,
})
C = ["#1f4e9c", "#c2401f", "#2a8a3e", "#7b3fa0", "#b8860b", "#444444"]   # one palette for every figure
W1, W2, H = 3.4, 7.0, 2.8                                                 # one-column / two-column widths (in)


def panel_label(ax, s):
    ax.text(-0.13, 1.02, s, transform=ax.transAxes, va="bottom", ha="left", fontsize=9, fontweight="bold")


def slope_ref(ax, x, y0, p, label, color="0.4"):
    """Reference line y = y0 (x/x[0])^-p through the first point."""
    x = np.asarray(x, float)
    ax.plot(x, y0*(x/x[0])**(-p), ls="--", color=color, lw=0.8, label=label)


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")


def need(paths):
    """List of paths that do not exist (the output was deleted); the figure is skipped if any is missing."""
    return [p for p in paths if not os.path.isdir(p)]


# ------------------------------------------------------------------------------------------------------- A
def fig_A(pe, out):
    base = os.path.join(pe, "bench", "A")
    runs = [os.path.join(base, f"sod_Te{tt}_N{n}") for tt in ("0.5", "2.0") for n in (200, 400, 800)]
    miss = need(runs)
    if miss:
        return miss
    print("Benchmark A (problem 8, t = 0.15, T_e/T_i = 0.5)")
    L1 = {}
    for d in runs:
        P = pb.read_input(d); R = Run(d); n = len(R.t) - 1; t = R.t[n]
        rho, p, pe_ = (R.field(v, n).mean(axis=1) for v in ("rho", "p", "pe"))
        ex = pb.tube_exact(P, R.x, t); ex["pi"] = ex["p"] - ex["pe"]
        L1[os.path.basename(d)] = {k: np.sum(abs(num - ex[k]))/np.sum(abs(ex[k]))
                                   for k, num in (("rho", rho), ("p", p), ("pe", pe_), ("pi", p - pe_))}
        if d.endswith("sod_Te0.5_N800"):
            prof = (R.x, rho, p, pe_, t, P)
    x, rho, p, pe_, t, P = prof
    xf = np.linspace(0.0, 2.0, 4001)
    ex = pb.tube_exact(P, xf, t)

    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, H), gridspec_kw={"width_ratios": [1.6, 1]})
    st = 6
    a.plot(xf, ex["rho"], color=C[0], lw=0.9, label=r"$n$ exact")
    a.plot(x[::st], rho[::st], "o", ms=2.2, mfc="none", mew=0.6, color=C[0], label=r"$n$, 800 cells")
    a.plot(xf, ex["pe"], color=C[1], lw=0.9, label=r"$p_e$ exact")
    a.plot(x[::st], pe_[::st], "s", ms=2.0, mfc="none", mew=0.6, color=C[1], label=r"$p_e$")
    a.plot(xf, ex["p"] - ex["pe"], color=C[2], lw=0.9, label=r"$p_i$ exact")
    a.plot(x[::st], (p - pe_)[::st], "^", ms=2.2, mfc="none", mew=0.6, color=C[2], label=r"$p_i$")
    a.set_xlim(0, 2); a.set_xlabel(r"$x$"); a.set_ylabel(r"$n/n_{\rm in}$,  $p/p_{\rm in}$")
    a.set_title(r"mirrored Sod tubes, $T_e/T_i = 0.5$, $t = 0.15$")
    a.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.93), columnspacing=0.8, handletextpad=0.4)
    panel_label(a, "(a)")
    N = np.array([200, 400, 800])
    for k, lab, c, m in (("rho", r"$n$", C[0], "o"), ("p", r"$p$", C[3], "D"), ("pe", r"$p_e$", C[1], "s")):
        e = [L1[f"sod_Te0.5_N{n}"][k] for n in N]
        b.loglog(N, e, m + "-", color=c, label=lab)
    slope_ref(b, N, 1.6*L1["sod_Te0.5_N200"]["rho"], 1, r"$\propto N^{-1}$")
    b.set_xlabel(r"cells in $x$, $N$"); b.set_ylabel(r"relative $L_1$ error")
    b.set_xticks(N); b.set_xticklabels([str(n) for n in N]); b.minorticks_off()
    b.legend(loc="lower left"); panel_label(b, "(b)")
    fig.tight_layout(); save(fig, out, "bench_A_shock_tube.png")
    for tt in ("0.5", "2.0"):
        e = [L1[f"sod_Te{tt}_N{n}"] for n in N]
        print(f"  T_e/T_i = {tt}: L1 rho {e[0]['rho']:.2e} {e[1]['rho']:.2e} {e[2]['rho']:.2e}  p {e[0]['p']:.2e} {e[1]['p']:.2e}"
              f" {e[2]['p']:.2e}  p_e {e[0]['pe']:.2e} {e[1]['pe']:.2e} {e[2]['pe']:.2e}  orders 400->800 rho "
              f"{pb.order(e[1]['rho'], e[2]['rho']):.2f} p {pb.order(e[1]['p'], e[2]['p']):.2f} p_e {pb.order(e[1]['pe'], e[2]['pe']):.2f}")
    return []


# ------------------------------------------------------------------------------------------------------- B
B_CASES = [("eta", r"$\eta$ only", 0), ("etaH_f1", r"$\eta=\eta_H$, $f_{eH}=1$", 1), ("etaH_f0.5", r"$f_{eH}=0.5$", 2),
           ("etaH_f0.17", r"$f_{eH}=0.17$", 3), ("etaH_f0", r"$f_{eH}=0$", 4), ("de0.5", r"$\eta$, $d_e=0.5$", 5)]


def fig_B(pe, out):
    base = os.path.join(pe, "bench", "B")
    runs = [os.path.join(base, f"{c}_di0_N{n}") for c, _, _ in B_CASES for n in (32, 64, 128)]
    miss = need(runs)
    if miss:
        return miss
    print("Benchmark B (problem 3, d_i = 0, t = 10)")

    def closed(P, t):
        g = P["gamma"]; eta, etaH, de, fe = P["eta"], P["etaH"], P["de"], P.get("f_eH", 1.0)
        lam = (eta + etaH)/(1.0 + de*de)
        return (g - 1.0)*(eta + fe*etaH)*(1.0 - np.exp(-2.0*lam*t))/(2.0*lam)

    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, H))
    N = np.array([32, 64, 128])
    for c, lab, ci in B_CASES:
        d = os.path.join(base, f"{c}_di0_N128")
        P = pb.read_input(d); R = Run(d); g = P["gamma"]
        pe0 = R.field("pe", 0).mean()
        dpe = np.array([R.field("pe", i).mean() - pe0 for i in range(len(R.t))])
        tt = np.linspace(0, R.t[-1], 200)
        a.plot(tt, closed(P, tt)/(g - 1.0), color=C[ci], lw=0.9)
        a.plot(R.t, dpe/(g - 1.0), "o", mfc="none", mew=0.7, color=C[ci], label=lab)
        err = []
        for n in N:
            dn = os.path.join(base, f"{c}_di0_N{n}"); Pn = pb.read_input(dn); Rn = Run(dn); k = len(Rn.t) - 1
            v = Rn.field("pe", k).mean() - Rn.field("pe", 0).mean(); x = closed(Pn, Rn.t[k])
            err.append(abs(v - x)/abs(x))
        b.loglog(N, err, "o-", color=C[ci], label=lab)
        print(f"  {c:11s} dp_e rel err N=32,64,128: {err[0]:.1e} {err[1]:.1e} {err[2]:.1e}  order 64->128 {pb.order(err[1], err[2]):.2f}")
    a.plot([], [], color="0.3", lw=0.9, label="closed form")
    a.set_xlabel(r"$t$"); a.set_ylabel(r"$\Delta\langle p_e\rangle/(\gamma-1) = \int_0^t (\eta + f_{eH}\eta_H)\,J^2\,dt'$")
    a.set_title(r"electron heating, $N = 128$ (markers) vs closed form (lines)")
    a.legend(loc="upper left", ncol=1); panel_label(a, "(a)")
    slope_ref(b, N, 0.5*1.2e-2, 2, r"$\propto N^{-2}$")
    b.set_xlabel(r"cells per side, $N$"); b.set_ylabel(r"relative error of $\Delta\langle p_e\rangle$ at $t=10$")
    b.set_xticks(N); b.set_xticklabels([str(n) for n in N]); b.minorticks_off()
    b.legend(loc="lower left", ncol=2, columnspacing=0.8); panel_label(b, "(b)")
    fig.tight_layout(); save(fig, out, "bench_B_ohmic_partition.png")
    return []


# ------------------------------------------------------------------------------------------------------- C
def fig_C(pe, out):
    base = os.path.join(pe, "bench", "C")
    names = ["di0.01_a0.2_800x128", "di0.02_a0.2_800x128", "di0.04_a0.2_800x128", "di0.01_a0.1_800x128",
             "di0.02_a0.1_800x128", "di0.04_a0.1_800x128", "control_di0.02_a0.2_800x128",
             "di0.01_a0.2_400x64", "di0.01_a0.2_1600x256", "di0.02_a0.2_400x64", "di0.02_a0.2_1600x256"]
    miss = need([os.path.join(base, n) for n in names])
    if miss:
        return miss
    print("Benchmark C (problem 9, t = 0.15; amplitude = x-integrated k_y Fourier amplitude of B_z)")
    S = {}
    for nm in names:
        R = Run(os.path.join(base, nm))
        amp, peak, bmax = [], [], []
        for i in range(len(R.t)):
            bz = R.field("b3", i); pk, a = pb.ky_amp(bz)
            amp.append(a.sum()*R.dx); peak.append(pk); bmax.append(abs(bz).max())
        S[nm] = dict(t=R.t, amp=np.array(amp), peak=np.array(peak), bmax=np.array(bmax))

    fig, ax = plt.subplots(2, 2, figsize=(W2, 2*H*0.95))
    a, b, c, d = ax.ravel()
    for di, ci in (("0.01", 0), ("0.02", 1), ("0.04", 2)):
        s = S[f"di{di}_a0.2_800x128"]
        a.plot(s["t"], s["amp"], "o-", color=C[ci], label=rf"$d_i = {di}$")
    a.set_xlabel(r"$t$"); a.set_ylabel(r"$k_y$ amplitude of $B_z$, $\int |\hat B_z|\,dx$")
    a.set_title(r"growth, $a = 0.2$, $800\times128$"); a.legend(loc="upper left")
    panel_label(a, "(a)")
    print("  growth (a = 0.2, 800x128), amplitude at t = 0.05, 0.10, 0.15:")
    for di in ("0.01", "0.02", "0.04"):
        s = S[f"di{di}_a0.2_800x128"]
        print(f"    d_i = {di}: " + " ".join(f"{v:.4e}" for v in s["amp"][1:]))
    av = np.array([0.0, 0.1, 0.2])
    print("  linearity in a (t = 0.15): amplitude(0.2)/amplitude(0.1)")
    for di, ci in (("0.01", 0), ("0.02", 1), ("0.04", 2)):
        y = np.array([0.0, S[f"di{di}_a0.1_800x128"]["amp"][-1], S[f"di{di}_a0.2_800x128"]["amp"][-1]])
        b.plot(av[1:], y[1:], "o", color=C[ci], label=rf"$d_i = {di}$")
        b.plot([0, 0.2], [0, 2*y[1]], "--", color=C[ci], lw=0.8)
        print(f"    d_i = {di}: {y[2]/y[1]:.3f}")
    b.plot([], [], "--", color="0.4", lw=0.8, label=r"linear from $a = 0.1$")
    b.set_xlim(0, 0.22); b.set_ylim(bottom=0)
    b.set_xlabel(r"modulation amplitude $a$"); b.set_ylabel(r"$k_y$ amplitude at $t = 0.15$")
    b.set_title(r"linearity in $a$, $800\times128$"); b.legend(loc="upper left")
    panel_label(b, "(b)")
    s, z = S["di0.02_a0.2_800x128"], S["control_di0.02_a0.2_800x128"]
    c.plot(s["t"], s["bmax"], "o-", color=C[1], label=r"modulation along $y$ ($d_i=0.02$, $a=0.2$)")
    c.plot(z["t"], z["bmax"], "s-", color=C[5], label=r"control: modulation along $x$")
    c.text(0.97, 0.12, rf"control: max$|B_z| = {z['bmax'].max():.0f}$ exactly at every output", transform=c.transAxes,
           ha="right", fontsize=7.5)
    c.set_xlabel(r"$t$"); c.set_ylabel(r"max $|B_z|$"); c.set_title(r"control case ($\nabla n \parallel \nabla p_e$)")
    c.legend(loc="center right"); panel_label(c, "(c)")
    print(f"  control: max|B_z| over all outputs = {z['bmax'].max():.1e}; main case max|B_z| at t = 0.15 = {s['bmax'][-1]:.3e}")
    Nx = np.array([400, 800, 1600])
    print("  resolution (a = 0.2, t = 0.15): integrated amplitude, peak amplitude")
    for di, ci in (("0.01", 0), ("0.02", 1)):
        g = [f"di{di}_a0.2_400x64", f"di{di}_a0.2_800x128", f"di{di}_a0.2_1600x256"]
        y = np.array([S[n]["amp"][-1] for n in g]); pk = np.array([S[n]["peak"][-1] for n in g])
        d.plot(Nx, y/y[-1], "o-", color=C[ci], label=rf"integrated, $d_i = {di}$")
        d.plot(Nx, pk/pk[-1], "s--", mfc="none", color=C[ci], label=rf"peak, $d_i = {di}$")
        print(f"    d_i = {di}: " + " ".join(f"{v:.4e}" for v in y) + " | " + " ".join(f"{v:.4e}" for v in pk))
    d.set_xscale("log"); d.set_xticks(Nx); d.set_xticklabels(["400×64", "800×128", "1600×256"]); d.minorticks_off()
    d.set_xlabel("grid"); d.set_ylabel(r"$k_y$ amplitude / value at $1600\times256$")
    d.set_title(r"resolution, $a = 0.2$, $t = 0.15$"); d.legend(loc="upper right", ncol=1); panel_label(d, "(d)")
    fig.tight_layout(); save(fig, out, "bench_C_shock_battery.png")
    return []


# ------------------------------------------------------------------------------------------------------- problem 4
def fig_P4(pe, out):
    runs = [os.path.join(pe, f"battery_N{n}_s9") for n in (32, 64, 128)]
    miss = need(runs)
    if miss:
        return miss
    print("Battery, problem 4 (rate (4 B_z(t1) - B_z(2 t1))/(2 t1), t1 = 0.01; a = b = 0.2, T0 = 0.1)")
    res = []
    for d in runs:
        R = Run(d); di = pb.read_input(d)["di"]
        i1, i2 = R.frame(R.t[1]), R.frame(R.t[2]); t1 = R.t[i1]
        rate = (4*R.field("b3", i1) - R.field("b3", i2))/(2*t1)
        X, Y = np.meshgrid(R.x, R.y, indexing="ij")
        ex = -di*0.2*0.2*0.1*np.sin(X)*np.sin(Y)/(1 + 0.2*np.cos(X))
        res.append(dict(N=len(R.x), x=R.x, y=R.y, rate=rate, ex=ex,
                        linf=abs(rate - ex).max()/abs(ex).max(), l2=np.sqrt(((rate - ex)**2).mean()/(ex**2).mean())))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, H))
    xf = np.linspace(0, 2*np.pi, 400)
    di = pb.read_input(runs[-1])["di"]
    for r, ci, m in zip(res, (C[1], C[2], C[0]), ("^", "s", "o")):
        k = np.argmin(abs(r["y"] - np.pi/2))
        st = max(1, r["N"]//32)
        a.plot(r["x"][::st], r["rate"][::st, k], m, mfc="none", mew=0.7, color=ci, label=rf"$N = {r['N']}$")
    yk = res[-1]["y"][np.argmin(abs(res[-1]["y"] - np.pi/2))]
    a.plot(xf, -di*0.2*0.2*0.1*np.sin(xf)*np.sin(yk)/(1 + 0.2*np.cos(xf)), color="k", lw=0.9, label="analytic")
    a.set_xlim(0, 2*np.pi); a.set_xticks([0, np.pi/2, np.pi, 3*np.pi/2, 2*np.pi])
    a.set_xticklabels([r"$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    a.set_xlabel(r"$x$ (cut at $y \approx \pi/2$)"); a.set_ylabel(r"$\partial_t B_z$")
    a.set_title(r"$\partial_t B_z = -d_i\,\partial_x n\,\partial_y T_e/n$"); a.legend(loc="lower right")
    panel_label(a, "(a)")
    N = np.array([r["N"] for r in res])
    b.loglog(N, [r["linf"] for r in res], "o-", color=C[0], label=r"$L_\infty$")
    b.loglog(N, [r["l2"] for r in res], "s-", color=C[1], label=r"$L_2$")
    slope_ref(b, N, 1.6*res[0]["linf"], 2, r"$\propto N^{-2}$")
    b.set_xticks(N); b.set_xticklabels([str(n) for n in N]); b.minorticks_off()
    b.set_xlabel(r"cells per side, $N$"); b.set_ylabel("relative error of the rate"); b.legend(loc="lower left")
    panel_label(b, "(b)")
    fig.tight_layout(); save(fig, out, "battery_p4.png")
    for i, r in enumerate(res):
        o = "" if i == 0 else f"  order Linf {np.log2(res[i-1]['linf']/r['linf']):.2f} L2 {np.log2(res[i-1]['l2']/r['l2']):.2f}"
        print(f"  N = {r['N']:3d}: Linf {r['linf']:.3e}  L2 {r['l2']:.3e}{o}")
    return []


# ------------------------------------------------------------------------------------------------------- problems 5, 10
def fig_baro(pe, out):
    sets = [("barotropic_N64_s9", r"problem 5, periodic, $N=64$", C[0], None),
            ("barowall_N64_t20", r"problem 10, walls, $N=64$", C[1], None),
            ("barowall_N64_t20", r"problem 10, $N=64$, interior", C[1], 2),
            ("barowall_N128_t5", r"problem 10, walls, $N=128$", C[2], None)]
    miss = need([os.path.join(pe, s[0]) for s in sets])
    if miss:
        return miss
    print("Barotropic (problems 5, 10): s_e uniform, so no battery; max|B_z| and max|s_e - s0|/s0 over time")
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, H))
    for nm, lab, c, cut in sets:
        R = Run(os.path.join(pe, nm)); g = pb.read_input(os.path.join(pe, nm))["gamma"]
        bz, ds = [], []
        for i in range(len(R.t)):
            f = R.field("b3", i)
            if cut:
                f = f[:, cut:-cut]
            bz.append(abs(f).max())
            s = R.field("pe", i)/R.field("rho", i)**g
            ds.append(abs(s - 0.3).max()/0.3)
        bz, ds = np.array(bz), np.array(ds)
        ls = ":" if cut else "-"
        a.semilogy(R.t[1:], bz[1:], ls, color=c, label=lab)
        if not cut:
            b.semilogy(R.t, np.maximum(ds, 1e-17), ls, color=c, label=lab)

        def at(tt):
            k = np.argmin(abs(R.t - tt))
            return bz[k] if abs(R.t[k] - tt) < 0.06 else np.nan
        print(f"  {lab:34s}: max|B_z| at t = 1, 5, end ({R.t[-1]:.1f}): {at(1):.2e} {at(5):.2e} {bz[-1]:.2e}; "
              f"max over run {bz.max():.2e}; max|s_e - s0|/s0 {ds.max():.1e}")
    a.axhline(1e-12, color="0.5", lw=0.6, ls="--")
    a.text(0.3, 1.25e-12, r"$10^{-12}$", fontsize=7, color="0.4")
    a.set_xlabel(r"$t$"); a.set_ylabel(r"max $|B_z|$  (B = 0 initially)"); a.set_ylim(1e-17, 1e-9)
    a.set_title(r"battery field of a barotropic state ($s_e$ uniform)"); a.legend(loc="upper right", ncol=1)
    panel_label(a, "(a)")
    b.set_xlabel(r"$t$"); b.set_ylabel(r"max $|s_e - s_0|/s_0$"); b.set_ylim(1e-17, 1e-12)
    b.set_title(r"electron entropy uniformity"); b.legend(loc="upper left"); panel_label(b, "(b)")
    fig.tight_layout(); save(fig, out, "barotropic_p5_p10.png")
    return []


# ------------------------------------------------------------------------------------------------------- whistler
def fig_whistler(wd, out):
    f = os.path.join(wd, "disp_de0.1.txt")
    miss = [f] if not os.path.isfile(f) else []
    if miss:
        return miss
    print("Whistler dispersion (problem 2, d_i = 0.5, d_e = 0.1; measured omega from disp_de0.1.txt)")
    di, de = 0.5, 0.1
    data, cur = {}, None
    for line in open(f):
        m = re.match(r"de0\.1_N(\d+):", line)
        if m:
            cur = int(m.group(1)); data[cur] = {}
            continue
        m = re.match(r"\s*m=\s*(\d+) R: w=([\d.]+).*?(?:L: w=([\d.]+))?\s*$", line)
        if m and cur:
            data[cur][int(m.group(1))] = (float(m.group(2)), float(m.group(3)) if m.group(3) else np.nan)

    def branch(k, s):    # (1 + d_e^2 k^2) w^2 - s d_i k^2 w - k^2 = 0, s = +1 R (whistler), -1 L
        A = 1 + de*de*k*k
        return (s*di*k*k + np.sqrt(di*di*k**4 + 4*A*k*k))/(2*A)

    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, H))
    kf = np.linspace(0.3, 13, 300)
    a.plot(kf, branch(kf, 1), color=C[0], lw=0.9, label=r"R (whistler), $d_e = 0.1$")
    a.plot(kf, branch(kf, -1), color=C[1], lw=0.9, label=r"L, $d_e = 0.1$")
    a.plot(kf, (di*kf*kf + np.sqrt(di*di*kf**4 + 4*kf*kf))/2, "--", color="0.5", lw=0.8, label=r"R, $d_e = 0$")
    k4 = np.array(sorted(data[400])); wr = np.array([data[400][k][0] for k in k4]); wl = np.array([data[400][k][1] for k in k4])
    a.plot(k4, wr, "o", mfc="none", mew=0.7, color=C[0], label=r"measured, $N = 400$")
    a.plot(k4, wl, "s", mfc="none", mew=0.7, color=C[1])
    a.set_xlabel(r"$k\,d_i/0.5$  (mode number, box $2\pi$)"); a.set_ylabel(r"$\omega$")
    a.set_xlim(0, 13); a.set_ylim(0, 45); a.set_title(r"$d_i = 0.5$, $d_e = 0.1$, $\mathbf{k}\parallel\mathbf{B}_0$")
    a.legend(loc="upper left"); panel_label(a, "(a)")
    print("  R branch relative error |w - w_th|/w_th:")
    for N, c, m in ((100, C[2], "^"), (200, C[1], "s"), (400, C[0], "o")):
        k = np.array(sorted(data[N])); w = np.array([data[N][kk][0] for kk in k])
        e = abs(w - branch(k, 1))/branch(k, 1)
        b.semilogy(k, e, m + "-", mfc="none", mew=0.7, color=c, label=rf"$N = {N}$")
        print(f"    N = {N}: k = 6 {e[k == 6][0]:.2e}, k = 12 {e[k == 12][0]:.2e}, max {e.max():.2e}")
    b.set_xlabel(r"mode number $k$"); b.set_ylabel(r"$|\omega - \omega_{\rm R}|/\omega_{\rm R}$")
    b.set_title("R branch, second-order convergence"); b.legend(loc="lower right"); panel_label(b, "(b)")
    fig.tight_layout(); save(fig, out, "whistler_dispersion.png")
    return []


# ------------------------------------------------------------------------------------------------------- main
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pe", default=os.path.expanduser("~/Research/runs/pe"))
    ap.add_argument("--whistler", default=os.path.expanduser("~/Research/runs/paper_1/validation/whistler_inertia"))
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "docs", "results", "figures"))
    A = ap.parse_args()
    os.makedirs(A.out, exist_ok=True)
    skipped = {}
    for name, fn, arg in (("A", fig_A, A.pe), ("B", fig_B, A.pe), ("C", fig_C, A.pe), ("problem 4", fig_P4, A.pe),
                          ("problems 5/10", fig_baro, A.pe), ("whistler", fig_whistler, A.whistler)):
        miss = fn(arg, A.out)
        if miss:
            skipped[name] = miss
            print(f"SKIPPED {name}: missing output " + ", ".join(miss))
    # the resistive-decay figure (decay_ratio.png) has no surviving output: its runs (problem 3, eta = 0.01, d_i = 0,
    # d_e = 0 and 0.5, N = 64, 128, 256, IHMHD2d c3d9863) are not under ~/Research/runs
    print("SKIPPED resistive decay (decay_ratio.png): the d_e = 0 / 0.5 decay runs at N = 64, 128, 256 are not on disk")
