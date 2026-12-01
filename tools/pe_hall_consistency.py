#!/usr/bin/env python3
"""pe_hall_consistency.py RUN T [x y ...] -- electron-energy consistency of the Hall transport (docs/pe_design.md 9.1).

Per cell, with the code's operators (pe_face_current, reconstruction_2d_SD2 + minmod3, pe_fluid_rhs, pe_edge_field,
efb_JE qc/qd), at fixed n:
  A = n^(gamma-1) R_s/(gamma-1)   electron energy change implied by the Hall flux of n s_e
  B = R_e + A[J.E_pe]             what e_f receives for electrons
NEW (2026-11-29): --sec9 RUN T, the same per-cell test for the scheme of design 9.2 (see ops9).
Printed twice: with the enthalpy flux as coded (H_e J_n) and corrected (H_e J_n / n). Points: the p_i minimum and
any (x, y) given; then statistics binned by the s_e jump. Analysis only.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run
FIX = False
def FIX_SET(v):
    global FIX
    FIX = v
def sh(a, dj, dk): return np.roll(np.roll(a, -dj, 0), -dk, 1)
def ops(n, pe, bz, h, hy, G, di, alpha):
    g1, cH = G - 1.0, G/(G - 1.0)
    s = pe / n**G; ns = n * s
    # ---- pe_face_current: node Bz, face-normal J
    BzN = 0.25 * (bz + sh(bz, 1, 0) + sh(bz, 0, 1) + sh(bz, 1, 1))     # node (j+1/2,k+1/2) at [j,k]
    Jx_xf = (BzN - sh(BzN, 0, -1)) / hy                                 # x-face (j+1/2,k)
    Jy_yf = -(BzN - sh(BzN, -1, 0)) / h                                 # y-face (j,k+1/2)
    
    # ---- reconstruction_2d_SD2 (uniform mesh)
    def minmod(a, b): return 0.5 * (np.sign(a) + np.sign(b)) * np.minimum(abs(a), abs(b))
    def mm3(a, b, c): return minmod(a, minmod(b, c))
    def slopes(u, dj, dk, d):
        up, um = sh(u, dj, dk), sh(u, -dj, -dk)
        return mm3(alpha * (up - u) / d, (up - um) / (2 * d), alpha * (u - um) / d)
    rec = {}
    for name, u in (("n", n), ("q", ns)):
        ux, uy = slopes(u, 1, 0, h), slopes(u, 0, 1, hy)
        rec[name] = dict(E=u + 0.5 * h * ux, W=u - 0.5 * h * ux, N=u + 0.5 * hy * uy, S=u - 0.5 * hy * uy)
    
    # ---- pe_fluid_rhs: upwind by -di J_n on the reconstructed s
    def face(Jn, nL, qL, nR, qR):
        sL, sR = qL / nL, qR / nR
        up = -di * Jn >= 0.0
        sf = np.where(up, sL, sR); nf = np.where(up, nL, nR)
        return -di * Jn * sf, -di * Jn * cH * sf * nf**(G - 1.0) if FIX else -di * Jn * cH * sf * nf**G
    Fs, Fe = face(Jx_xf, rec["n"]["E"], rec["q"]["E"], sh(rec["n"]["W"], 1, 0), sh(rec["q"]["W"], 1, 0))
    Gs, Ge = face(Jy_yf, rec["n"]["N"], rec["q"]["N"], sh(rec["n"]["S"], 0, 1), sh(rec["q"]["S"], 0, 1))
    Rs = -(Fs - sh(Fs, -1, 0)) / h - (Gs - sh(Gs, 0, -1)) / hy
    Re = -(Fe - sh(Fe, -1, 0)) / h - (Ge - sh(Ge, 0, -1)) / hy
    
    # ---- pe_edge_field
    Tc = s * n**g1; hc = G * Tc / g1; lc = np.log(s)
    hN = 0.25 * (hc + sh(hc, 1, 0) + sh(hc, 0, 1) + sh(hc, 1, 1)); lN = 0.25 * (lc + sh(lc, 1, 0) + sh(lc, 0, 1) + sh(lc, 1, 1))
    E1 = -di * ((hN - sh(hN, 0, -1)) / hy - 0.5 * (Tc + sh(Tc, 1, 0)) * (lN - sh(lN, 0, -1)) / (g1 * hy))   # Ey, x-face
    E0 = -di * ((hN - sh(hN, -1, 0)) / h - 0.5 * (Tc + sh(Tc, 0, 1)) * (lN - sh(lN, -1, 0)) / (g1 * h))     # Ex, y-face
    
    # ---- efb_JE (qc, qd terms with the E_pe part of the edge field)
    qc = -(sh(bz, 1, 0) - bz) / h * E1       # Jy(x-face) Ey
    qd = (sh(bz, 0, 1) - bz) / hy * E0       # Jx(y-face) Ex
    JE = 0.5 * (qc + sh(qc, -1, 0)) + 0.5 * (qd + sh(qd, 0, -1))
    
    A = n**g1 * Rs / g1
    B = Re + JE
    D = A - B
    
    return A, B, Re, JE, Rs
# NEW (2026-11-29): the scheme of design 9.2 (pe_hall_stage). x periodic, y walls (GEM): the y ghost rows mirror the
# interior (as boundary_conditions), J_n, F_s and G vanish on the wall y-faces (rows 1 and K+1 of the padded arrays),
# Ex vanishes on the wall edges. A = phi Rq, B = Re + JE with Re = phi Rq - A[J^c.E_pe] booked as in pe_hall_stage and
# JE from the efb_JE replica (qc, qd), so A - B tests the edge booking and sum Re tests M^T against M.
def ops9(n, pe, bz, h, hy, G, di, alpha):
    g1 = G - 1.0; s = pe/n**G; q = n*s; phi = n**g1/g1
    Ky = n.shape[1]; wall = np.zeros(n.shape, bool); wall[:, 1] = wall[:, Ky - 3] = True   # y-face rows 1 and K+1
    BzN = 0.25*(bz + sh(bz, 1, 0) + sh(bz, 0, 1) + sh(bz, 1, 1))
    Jx = (BzN - sh(BzN, 0, -1))/hy; Jy = np.where(wall, 0.0, -(BzN - sh(BzN, -1, 0))/h)
    def minmod(a, b): return 0.5*(np.sign(a) + np.sign(b))*np.minimum(abs(a), abs(b))
    def rec(u):
        ux = minmod(alpha*(sh(u, 1, 0) - u)/h, minmod((sh(u, 1, 0) - sh(u, -1, 0))/(2*h), alpha*(u - sh(u, -1, 0))/h))
        uy = minmod(alpha*(sh(u, 0, 1) - u)/hy, minmod((sh(u, 0, 1) - sh(u, 0, -1))/(2*hy), alpha*(u - sh(u, 0, -1))/hy))
        return u + 0.5*h*ux, u - 0.5*h*ux, u + 0.5*hy*uy, u - 0.5*hy*uy
    nE, nW, nN, nS = rec(n); qE, qW, qN, qS = rec(q)
    sx = np.where(-di*Jx >= 0, qE/nE, sh(qW, 1, 0)/sh(nW, 1, 0))
    sy = np.where(-di*Jy >= 0, qN/nN, sh(qS, 0, 1)/sh(nS, 0, 1))
    Fx = -di*Jx*sx; Gx = -di*sx*(sh(phi, 1, 0) - phi)/h
    Fy = -di*Jy*sy; Gy = np.where(wall, 0.0, -di*sy*(sh(phi, 0, 1) - phi)/hy)
    Ey = 0.25*(sh(Gy, 0, -1) + Gy + sh(Gy, 1, -1) + sh(Gy, 1, 0))
    Ex = np.where(wall, 0.0, 0.25*(sh(Gx, -1, 0) + Gx + sh(Gx, -1, 1) + sh(Gx, 0, 1)))
    Rq = -(Fx - sh(Fx, -1, 0))/h - (Fy - sh(Fy, 0, -1))/hy
    qc = -(sh(bz, 1, 0) - bz)/h*Ey; qd = (sh(bz, 0, 1) - bz)/hy*Ex
    JE = 0.5*(qc + sh(qc, -1, 0)) + 0.5*(qd + sh(qd, 0, -1))
    A = phi*Rq; Re = A - JE                    # pe_hall_stage's Ref
    return A, Re + JE, Re, JE, Rq
if len(sys.argv) > 1 and sys.argv[1] == "--sec9":
    run, T = sys.argv[2], float(sys.argv[3])
    G, di, alpha = 1.666666667, 1.0, 1.3; g1 = G - 1
    R = Run(run); f = R.frame(T); h, hy = R.dx, R.dy
    pad = lambda a: np.pad(np.pad(a, ((2, 2), (0, 0)), mode="wrap"), ((0, 0), (2, 2)), mode="symmetric")
    n = pad(R.field("rho", f)); pe = pad(R.field("pe", f)); bz = pad(R.field("b3", f)); pi = pad(R.field("p", f)) - pe
    A, B, Re, JE, Rq = ops9(n, pe, bz, h, hy, G, di, alpha); I = (slice(2, -2), slice(2, -2))
    D = (A - B)[I]
    print(f"== {run}  t = {T:g}  (design 9.2 operators; analysis replica)")
    print(f"   max|A - B| {abs(D).max():.3e}   max|A| {abs(A[I]).max():.3e}   max|A - B|/max|A| {abs(D).max()/abs(A[I]).max():.2e}")
    print(f"   |sum Re dA|/sum|Re dA| {abs(Re[I].sum())/abs(Re[I]).sum():.2e}   max per-cell |A - B|/[p_i/(g-1)] {abs(D/(pi[I]/g1)).max():.2e}")
    sys.exit(0)
# NEW (2026-11-29): --mms, unit test on manufactured periodic fields with J != 0 (tests/test_pe_hall.sh).
# Requires |A - B| to converge at first order with the corrected flux (observed order >= 0.8 on each doubling,
# N = 64..512; 32 -> 64 is pre-asymptotic, order 0.77) and the old flux to fail (no convergence: error ratio < 1.2). Exit 0 = pass.
if len(sys.argv) > 1 and sys.argv[1] == "--mms":
    G = 5.0/3.0; ok = True
    for fix in (True, False):
        FIX_SET(fix); errs = []
        for N in (64, 128, 256, 512):
            h = 2*np.pi/N; x = (np.arange(N) + 0.5)*h
            X, Y = np.meshgrid(x, x, indexing="ij")
            n = 1 + 0.3*np.cos(X)*np.cos(2*Y); s = 0.2 + 0.1*np.sin(X + Y); bz = np.sin(X)*np.cos(Y)
            A, B, Re, JE, Rs = ops(n, s*n**G, bz, h, h, G, 1.0, 1.3)
            errs.append(np.abs(A - B).max())
        orders = [np.log2(errs[i]/errs[i+1]) for i in range(len(errs) - 1)]
        print(f"{'corrected' if fix else 'old      '} flux: max|A-B| " + " ".join(f"{e:.3e}" for e in errs)
              + "   orders " + " ".join(f"{o:.2f}" for o in orders))
        good = min(orders) >= 0.8 if fix else max(errs[i]/errs[i+1] for i in range(len(errs) - 1)) < 1.2
        ok = ok and good
    print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)

run, T = sys.argv[1], float(sys.argv[2]); pts=[(float(sys.argv[i]),float(sys.argv[i+1])) for i in range(3,len(sys.argv),2)]
G, di, alpha = 1.666666667, 1.0, 1.3; g1=G-1
R=Run(run); f=R.frame(T); h,hy=R.dx,R.dy
pad=lambda a: np.pad(np.pad(a,((2,2),(0,0)),mode="wrap"),((0,0),(2,2)),mode="edge")
n=pad(R.field("rho",f)); pe=pad(R.field("pe",f)); bz=pad(R.field("b3",f)); p=pad(R.field("p",f)); pi=p-pe
s=pe/n**G
I=(slice(2,-2),slice(2,-2))
X,Y=np.meshgrid(np.concatenate([[0,0],R.x,[0,0]]),np.concatenate([[0,0],R.y,[0,0]]),indexing="ij")
ts=[float(l.split()[2]) for l in open(os.path.join(run,"run.log"),errors="ignore") if l.startswith("PE t")]
k=int(np.argmin(np.abs(np.array(ts)-T))); k=min(k, len(ts)-2); dt=ts[k+1]-ts[k]   # last frame: previous step
jump=np.maximum.reduce([abs(sh(s,1,0)-s),abs(s-sh(s,-1,0)),abs(sh(s,0,1)-s),abs(s-sh(s,0,-1))])/s
m=np.unravel_index(np.argmin(pi[I]),pi[I].shape); m=(m[0]+2,m[1]+2)
print(f"== t = {T:g}  fluid dt {dt:.3e}  p_i min at ({X[m]:+.2f},{Y[m]:+.2f}) = {pi[m]:.3e}")
for fix in (False, True):
    FIX_SET(fix)
    A,B,Re,JE,Rs=ops(n,pe,bz,h,hy,G,di,alpha); D=A-B
    print(f"  -- enthalpy flux {'corrected (1/n)' if fix else 'as coded'}")
    print("     (x, y)          s_e jump   A           B           A-B        (A-B)/(|A|+|B|)  dt(A-B)/[p_i/(g-1)]")
    for (x0,y0) in [(X[m],Y[m])]+pts:
        j=int(np.argmin(np.abs(X[:,3]-x0))); kk=int(np.argmin(np.abs(Y[3,:]-y0)))
        print(f"     ({X[j,kk]:+.2f},{Y[j,kk]:+.2f})   {jump[j,kk]:8.2e}  {A[j,kk]:+.3e}  {B[j,kk]:+.3e}  {D[j,kk]:+.3e}  {D[j,kk]/(abs(A[j,kk])+abs(B[j,kk])):+8.2e}        {dt*D[j,kk]/(pi[j,kk]/g1):+.2e}")
    act=(abs(A[I])+abs(B[I]))>1e-3*(abs(A[I])+abs(B[I])).max(); rel=abs(D[I])/(abs(A[I])+abs(B[I])+1e-300); jj=jump[I]
    print("     s_e jump bin    cells   median rel   95th pct rel   max|A-B|")
    for lo,hi in ((0,0.01),(0.01,0.03),(0.03,0.1),(0.1,0.3),(0.3,10)):
        sel=act&(jj>=lo)&(jj<hi)
        if sel.sum(): print(f"     [{lo:4.2f},{hi:5.2f})  {sel.sum():7d}   {np.median(rel[sel]):9.2e}   {np.percentile(rel[sel],95):9.2e}     {abs(D[I][sel]).max():.3e}")
    ratio=dt*D[I]/(pi[I]/g1); w=np.unravel_index(np.argmax(ratio),ratio.shape)
    print(f"     largest per-step ion-energy drain dt(A-B)/[p_i/(g-1)] = {ratio[w]:+.2e} at ({X[w[0]+2,w[1]+2]:+.2f},{Y[w[0]+2,w[1]+2]:+.2f}), s_e jump {jj[w]:.2e}")
