#!/usr/bin/env python3
# pe_wall_check.py -- offline check of the wall rule for E_pe (docs/pe_design.md 10.1). Analysis only, no solver.
# Offline replica of pe_hall_stage with conducting y walls (ghosts mirrored as boundary_conditions: n, q, Bz even),
# x periodic. Index layout as the C++ (J+4, K+4), interior 2..J+1, 2..K+1.
# Wall rule options for Ex on the wall edges (k = 1 bottom, k = K+1 top):
#   'zero' : Ex = 0 (current, as C_flux_em)
#   'grad' : Ex = gradient part only, -(Psi(j+1,r) - Psi(j-1,r))/(2 dx), Psi = d_i s phi (= d_i T_e/(gamma-1)) on the
#            first interior row r (2 bottom, K+1 top); the -T grad s part is zeroed
import numpy as np
G = 5/3; g1 = G - 1; di = 1.0; al = 1.3
def mm(a, b): return 0.5*(np.sign(a) + np.sign(b))*np.minimum(abs(a), abs(b))
def mm3(a, b, c): return mm(a, mm(b, c))
def ghosts(f):   # x periodic, y even mirror (f(.,1)=f(.,2), f(.,0)=f(.,3), top likewise)
    J, K = f.shape[0] - 4, f.shape[1] - 4
    f[0], f[1], f[J+2], f[J+3] = f[J], f[J+1], f[2], f[3]
    f[:, 1], f[:, 0], f[:, K+2], f[:, K+3] = f[:, 2], f[:, 3], f[:, K+1], f[:, K]
def stage(n, q, bz, dx, dy, rule):
    J, K = n.shape[0] - 4, n.shape[1] - 4
    Z = lambda: np.zeros((J+4, K+4))
    BzN = Z(); BzN[:J+3, :K+3] = 0.25*(bz[:J+3, :K+3] + bz[1:J+4, :K+3] + bz[:J+3, 1:K+4] + bz[1:J+4, 1:K+4])
    Jx = Z(); Jy = Z()
    Jx[:J+3, 1:K+3] = (BzN[:J+3, 1:K+3] - BzN[:J+3, :K+2])/dy
    Jy[1:J+3, :K+3] = -(BzN[1:J+3, :K+3] - BzN[:J+2, :K+3])/dx
    Jy[:, 1] = 0; Jy[:, K+1] = 0
    rec = {}
    for nm, u in (("n", n), ("q", q)):
        E, W, N, S = Z(), Z(), Z(), Z()
        c = (slice(1, J+3), slice(1, K+3)); xp = (slice(2, J+4), slice(1, K+3)); xm = (slice(0, J+2), slice(1, K+3))
        yp = (slice(1, J+3), slice(2, K+4)); ym = (slice(1, J+3), slice(0, K+2))
        ux = mm3(al*(u[xp] - u[c])/dx, (u[xp] - u[xm])/(2*dx), al*(u[c] - u[xm])/dx)
        uy = mm3(al*(u[yp] - u[c])/dy, (u[yp] - u[ym])/(2*dy), al*(u[c] - u[ym])/dy)
        E[c] = u[c] + 0.5*dx*ux; W[c] = u[c] - 0.5*dx*ux; N[c] = u[c] + 0.5*dy*uy; S[c] = u[c] - 0.5*dy*uy
        rec[nm] = (E, W, N, S)
    phi = n**g1/g1
    (nE, nW, nN, nS), (qE, qW, qN, qS) = rec["n"], rec["q"]
    Fx, Gx, Fy, Gy = Z(), Z(), Z(), Z()
    for k in range(1, K+3):
        for j in range(1, J+2):
            s = qE[j,k]/nE[j,k] if -di*Jx[j,k] >= 0 else qW[j+1,k]/nW[j+1,k]
            Fx[j,k] = -di*Jx[j,k]*s; Gx[j,k] = -di*s*(phi[j+1,k] - phi[j,k])/dx
    for k in range(1, K+2):
        for j in range(1, J+3):
            s = qN[j,k]/nN[j,k] if -di*Jy[j,k] >= 0 else qS[j,k+1]/nS[j,k+1]
            Fy[j,k] = -di*Jy[j,k]*s; Gy[j,k] = -di*s*(phi[j,k+1] - phi[j,k])/dy
    Fy[:, 1] = Fy[:, K+1] = Gy[:, 1] = Gy[:, K+1] = 0
    Ex, Ey = Z(), Z()
    Ey[1:J+2, 2:K+2] = 0.25*(Gy[1:J+2, 1:K+1] + Gy[1:J+2, 2:K+2] + Gy[2:J+3, 1:K+1] + Gy[2:J+3, 2:K+2])
    Ex[2:J+2, 1:K+2] = 0.25*(Gx[1:J+1, 1:K+2] + Gx[2:J+2, 1:K+2] + Gx[1:J+1, 2:K+3] + Gx[2:J+2, 2:K+3])
    if rule == "zero":
        Ex[:, 1] = Ex[:, K+1] = 0
    else:
        Psi = di*(q/n)*phi
        for (kw, r) in ((1, 2), (K+1, K+1)):
            Ex[2:J+2, kw] = -(Psi[3:J+3, r] - Psi[1:J+1, r])/(2*dx)
    curl = -(Ey[2:J+2, 2:K+2] - Ey[1:J+1, 2:K+2])/dx + (Ex[2:J+2, 2:K+2] - Ex[2:J+2, 1:K+1])/dy
    Rq = -(Fx[2:J+2, 2:K+2] - Fx[1:J+1, 2:K+2])/dx - (Fy[2:J+2, 2:K+2] - Fy[2:J+2, 1:K+1])/dy
    qc = -(bz[2:J+3, :] - bz[1:J+2, :])/dx*Ey[1:J+2, :]
    qd = (bz[:, 2:K+3] - bz[:, 1:K+2])/dy*Ex[:, 1:K+2]
    AE = 0.5*(qc[1:, 2:K+2] + qc[:-1, 2:K+2]) + 0.5*(qd[2:J+2, 1:] + qd[2:J+2, :-1])
    return curl, phi[2:J+2, 2:K+2]*Rq, AE
def fields(J, K, Lx, Ly, uniform_s, seed=0):
    dx, dy = Lx/J, Ly/K
    x = (np.arange(J+4) - 1.5)*dx; y = (np.arange(K+4) - 1.5)*dy - Ly/2
    X, Y = np.meshgrid(x, y, indexing="ij")
    n = 1 + 0.4*np.cos(2*np.pi*X/Lx)*np.cos(np.pi*Y/Ly) + 0.2*np.sin(4*np.pi*X/Lx)   # n varies along and normal to the wall
    s = 0.3*np.ones_like(n) if uniform_s else 0.3*(1 + 0.2*np.sin(2*np.pi*X/Lx + 2*np.pi*Y/Ly))
    bz = np.sin(2*np.pi*X/Lx)*np.cos(np.pi*Y/Ly) + 0.3*np.cos(4*np.pi*X/Lx + 0.5)   # Bz != 0 at the wall: J_n mixed signs
    for f in (n, s, bz): ghosts(f)
    return n, n*s, bz, dx, dy
for J, K in ((32, 32), (64, 64), (128, 128)):
    for uni in (True, False):
        n, q, bz, dx, dy = fields(J, K, 2*np.pi, 2*np.pi, uni)
        out = []
        for rule in ("zero", "grad"):
            c, A, AE = stage(n, q, bz, dx, dy, rule)
            scale = di*0.3*np.abs(np.gradient(n[2:J+2, 2:K+2], dx, axis=0)).max()*np.abs(np.gradient(n[2:J+2, 2:K+2]**g1/g1, dy, axis=1)).max()
            out.append(f"{rule}: wall rows {abs(c[:, [0, -1]]).max():.2e} interior {abs(c[:, 1:-1]).max():.2e}  "
                       f"sum(A)-sum(AE) {abs(A.sum() - AE.sum())/abs(A).sum():.1e}")
        print(f"N {J:3d} {'uniform s' if uni else 'varying s'}  | " + "  | ".join(out))
