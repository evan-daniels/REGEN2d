#!/usr/bin/env python3
"""oblique_dispersion.py RUN [RUN ...] -- problem 6 linear-wave test (docs/pe_design.md 7.4).

Analytic: the model linearized about n = 1, v = 0, B0 = (cos th, sin th, 0), total pressure p0, k along x
(so dBx = 0). With B' = (1 + d_e^2 k^2) B for a perturbation and E = -v x B' + d_i J x B' - d_i grad p_e / n:
    -i w v  = -i k p x_hat + J x B0,          J = i k x_hat x B
    -i w p  = -gamma p0 i k vx
    -i w (1 + d_e^2 k^2) B = -i k x_hat x E,  E = -v x B0 + d_i J x B0     (grad p_e has no curl: no T_e/T_i dependence)
State (vx, vy, vz, By, Bz, p): 6 roots w(k) = +/- fast, Alfven/KAW, slow.

Measured: for each mode k = 1..8 the x-Fourier coefficients of (vx, vz, By, Bz) (y-averaged) over all frames,
fitted jointly with a 6-term multichannel matrix pencil. Each analytic root is matched to the nearest fitted root.
With several runs, also prints the max difference of By, Bz, vx, vz between each run and the first, relative to the
perturbation amplitude (8 eps = 8e-4)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run

def params(path):
    l = open(os.path.join(path, "input")).read().split("\n")
    v = lambda name: float(l[[i for i, s in enumerate(l) if s.startswith(name)][0] + 1])
    return dict(gamma=v("gamma"), di=v("di"), de=v("d_e"))

def analytic(k, di, de, gamma, th=np.pi / 3, p0=0.5):
    B0 = np.array([np.cos(th), np.sin(th), 0.0])
    xh = np.array([1.0, 0, 0])
    # rates: d/dt X = A X with X = (v, B, p) restricted to By, Bz; build by applying the linear operator to unit vectors
    def rhs(X):
        v, B, p = X[0:3], np.array([0, X[3], X[4]]), X[5]
        J = 1j * k * np.cross(xh, B)
        dv = -1j * k * p * xh + np.cross(J, B0)
        E = -np.cross(v, B0) + di * np.cross(J, B0)
        dB = -1j * k * np.cross(xh, E) / (1 + de * de * k * k)
        dp = -gamma * p0 * 1j * k * v[0]
        return np.array([dv[0], dv[1], dv[2], dB[1], dB[2], dp])
    A = np.array([rhs(e) for e in np.eye(6, dtype=complex)]).T
    w = 1j * np.linalg.eigvals(A)        # X ~ exp(-i w t): dX/dt = -i w X
    return np.sort(w.real)

def pencil(Y, dt, M=6):
    """Y: (channels, frames). Returns M complex frequencies w (signal ~ exp(-i w t))."""
    C, N = Y.shape
    Lp = N // 2
    H = np.vstack([np.array([y[i:i + Lp + 1] for i in range(N - Lp)]) for y in Y])   # stacked Hankel
    U, s, Vh = np.linalg.svd(H, full_matrices=False)
    V = Vh[:M].conj().T
    V1, V2 = V[:-1], V[1:]
    z = np.linalg.eigvals(np.linalg.pinv(V1) @ V2)
    return 1j * np.log(z) / dt

def measured(r, k):
    nf = len(r.t)
    dt = r.t[1] - r.t[0]
    Nx = len(r.x)
    ch = []
    for var in ("u1", "u3", "b2", "b3"):
        a = np.array([r.field(var, i).mean(axis=1) for i in range(nf)])
        c = np.fft.fft(a, axis=1)[:, k] / Nx
        ch.append(c / max(np.abs(c).max(), 1e-300))
    return pencil(np.array(ch), dt), dt

# NEW (2026-11-21): per-branch fit. Project the state (vx, vy, vz, By, Bz, p) at wavenumber k onto the analytic left
# eigenvectors, a_i(t) = l_i . X_k(t) = c_i exp(-i w_i t), and fit one complex frequency per branch: Re w from the
# unwrapped phase slope, gamma = Im w from the slope of log|a_i| (least squares over all frames).
def eig_system(k, di, de, gamma, th=np.pi / 3, p0=0.5):
    B0 = np.array([np.cos(th), np.sin(th), 0.0]); xh = np.array([1.0, 0, 0])
    def rhs(X):
        v, B, p = X[0:3], np.array([0, X[3], X[4]]), X[5]
        J = 1j * k * np.cross(xh, B)
        dv = -1j * k * p * xh + np.cross(J, B0)
        E = -np.cross(v, B0) + di * np.cross(J, B0)
        dB = -1j * k * np.cross(xh, E) / (1 + de * de * k * k)
        return np.array([dv[0], dv[1], dv[2], dB[1], dB[2], -gamma * p0 * 1j * k * v[0]])
    A = np.array([rhs(e) for e in np.eye(6, dtype=complex)]).T
    lam, Rv = np.linalg.eig(A)
    w = 1j * lam
    o = np.argsort(w.real)
    return w[o], np.linalg.inv(Rv[:, o])      # rows of inv(R) = left eigenvectors

def branch_fit(r, k, pr):
    nf = len(r.t); Nx = len(r.x)
    X = []
    for var in ("u1", "u2", "u3", "b2", "b3", "p"):
        a = np.array([r.field(var, i).mean(axis=1) for i in range(nf)])
        X.append(np.fft.fft(a, axis=1)[:, k] / Nx)
    X = np.array(X)                                   # (6, frames)
    w, Lv = eig_system(k, pr["di"], pr["de"], pr["gamma"])
    A = Lv @ X                                        # (6 branches, frames)
    out = []
    for i in range(6):
        ph = np.unwrap(np.angle(A[i])); la = np.log(np.abs(A[i]))
        wr = -np.polyfit(r.t, ph, 1)[0]; gi = np.polyfit(r.t, la, 1)[0]
        out.append((w[i].real, wr, gi, np.abs(A[i]).max()))
    return out

if len(sys.argv) > 1 and sys.argv[1] == "--branch":
    names = ["-fast", "-alfven", "-slow", "+slow", "+alfven", "+fast"]
    for path in sys.argv[2:]:
        pr = params(path); r = Run(path)
        print(f"== {path}  frames {len(r.t)}  t_end {r.t[-1]:g}")
        print("   k  branch     w_analytic   w_fit      rel err    gamma (= Im w)   gamma/|w|   amplitude")
        for k in range(1, 9):
            for nm, (wa, wf, g, amp) in zip(names, branch_fit(r, k, pr)):
                print(f"  {k:2d}  {nm:8s} {wa:+11.5f} {wf:+11.5f}  {abs(wf - wa)/abs(wa):9.2e}  {g:+12.4e}  {abs(g/wa):9.2e}  {amp:9.2e}")
    sys.exit(0)

runs = sys.argv[1:]
base = None
for path in runs:
    pr = params(path)
    r = Run(path)
    worst = 0.0
    print(f"== {path}  d_i {pr['di']}  d_e {pr['de']}  frames {len(r.t)}")
    for k in range(1, 9):
        wa = analytic(k, pr["di"], pr["de"], pr["gamma"])
        wm, dt = measured(r, k)
        errs = [np.min(np.abs(wm.real - w)) / abs(w) for w in wa]
        worst = max(worst, max(errs))
        print(f"  k {k}: analytic " + " ".join(f"{w:+8.4f}" for w in wa)
              + "   max rel err %.2e" % max(errs))
    print(f"  worst relative frequency error {worst:.3e}")
    if base is None:
        base = r
    else:
        d = 0.0
        n = min(len(base.t), len(r.t))
        for var in ("b2", "b3", "u1", "u3"):
            for i in range(n):
                d = max(d, np.abs(r.field(var, i) - base.field(var, i)).max())
        print(f"  max |difference| from {runs[0]} (By, Bz, vx, vz, all frames) / (8 eps) = {d / 8e-4:.3e}")
