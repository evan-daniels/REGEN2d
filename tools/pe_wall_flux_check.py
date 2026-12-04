#!/usr/bin/env python3
# pe_wall_flux_check.py -- offline multi-stage check of the wall treatment of design 9.2 / 10.1 / 10.1a
# (docs/pe_design.md). Analysis only, no solver.
# Replica of pe_hall_stage (C++ index layout, J+4 x K+4, interior 2..J+1, 2..K+1; x periodic, conducting y walls with
# n, q = n s_e, Bz mirrored even), evolved with SSP-RK3 with n frozen: Bz_t = -curl E_pe, q_t = Rq.
# Wall options:
#   'zero'   : J_n = F_s = 0 on the wall y-faces (9.2 as committed); Ref = phi Rq - A[J^c.E_pe]
#   'mirror' : J_n on the wall faces from the mirrored Bz (the current the field solver implies), F_s = -d_i J_n s^up
#              there too; Ref books the wall enthalpy flux phi F_s back into the wall row (10.1a)
# Both use the 10.1 wall Ex (gradient part, -d/dx Psi, Psi = d_i s phi on the wall row) and the option (b) booking of
# its Poynting flux. Per stage it records the wall-row Rq and battery (curl E_pe), and the two global sums the solver's
# total energy rests on: sum(divS) - sum(Pw) (Poynting through the wall minus its booking) and sum(Ref) (redistribution).
import sys
import numpy as np
G = 5/3; g1 = G - 1; di = 1.0; al = 1.3
def mm(a, b): return 0.5*(np.sign(a) + np.sign(b))*np.minimum(abs(a), abs(b))
def mm3(a, b, c): return mm(a, mm(b, c))
def ghosts(f):
    J, K = f.shape[0] - 4, f.shape[1] - 4
    f[0], f[1], f[J+2], f[J+3] = f[J], f[J+1], f[2], f[3]
    f[:, 1], f[:, 0], f[:, K+2], f[:, K+3] = f[:, 2], f[:, 3], f[:, K+1], f[:, K]
def stage(n, q, bz, dx, dy, wall):
    J, K = n.shape[0] - 4, n.shape[1] - 4
    Z = lambda: np.zeros((J+4, K+4))
    BzN = Z(); BzN[:J+3, :K+3] = 0.25*(bz[:J+3, :K+3] + bz[1:J+4, :K+3] + bz[:J+3, 1:K+4] + bz[1:J+4, 1:K+4])
    Jx = Z(); Jy = Z()
    Jx[:J+3, 1:K+3] = (BzN[:J+3, 1:K+3] - BzN[:J+3, :K+2])/dy
    Jy[1:J+3, :K+3] = -(BzN[1:J+3, :K+3] - BzN[:J+2, :K+3])/dx
    if wall == "zero":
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
    sx = np.where(-di*Jx[1:J+2, 1:K+3] >= 0, qE[1:J+2, 1:K+3]/nE[1:J+2, 1:K+3], qW[2:J+3, 1:K+3]/nW[2:J+3, 1:K+3])
    Fx[1:J+2, 1:K+3] = -di*Jx[1:J+2, 1:K+3]*sx; Gx[1:J+2, 1:K+3] = -di*sx*(phi[2:J+3, 1:K+3] - phi[1:J+2, 1:K+3])/dx
    sy = np.where(-di*Jy[1:J+3, 1:K+2] >= 0, qN[1:J+3, 1:K+2]/nN[1:J+3, 1:K+2], qS[1:J+3, 2:K+3]/nS[1:J+3, 2:K+3])
    Fy[1:J+3, 1:K+2] = -di*Jy[1:J+3, 1:K+2]*sy; Gy[1:J+3, 1:K+2] = -di*sy*(phi[1:J+3, 2:K+3] - phi[1:J+3, 1:K+2])/dy
    Gy[:, 1] = Gy[:, K+1] = 0
    if wall == "zero":
        Fy[:, 1] = Fy[:, K+1] = 0
    Ex, Ey = Z(), Z()
    Ey[1:J+2, 2:K+2] = 0.25*(Gy[1:J+2, 1:K+1] + Gy[1:J+2, 2:K+2] + Gy[2:J+3, 1:K+1] + Gy[2:J+3, 2:K+2])
    Ex[2:J+2, 1:K+2] = 0.25*(Gx[1:J+1, 1:K+2] + Gx[2:J+2, 1:K+2] + Gx[1:J+1, 2:K+3] + Gx[2:J+2, 2:K+3])
    Psi = di*(q/n)*phi
    for (kw, r) in ((1, 2), (K+1, K+1)):
        Ex[2:J+2, kw] = -(Psi[3:J+3, r] - Psi[1:J+1, r])/(2*dx)
    I = (slice(2, J+2), slice(2, K+2))
    curl = -(Ey[2:J+2, 2:K+2] - Ey[1:J+1, 2:K+2])/dx + (Ex[2:J+2, 2:K+2] - Ex[2:J+2, 1:K+1])/dy
    Rq = -(Fx[2:J+2, 2:K+2] - Fx[1:J+1, 2:K+2])/dx - (Fy[2:J+2, 2:K+2] - Fy[2:J+2, 1:K+1])/dy
    qc = -(bz[2:J+3, :] - bz[1:J+2, :])/dx*Ey[1:J+2, :]
    qd = (bz[:, 2:K+3] - bz[:, 1:K+2])/dy*Ex[:, 1:K+2]
    AE = 0.5*(qc[1:, 2:K+2] + qc[:-1, 2:K+2]) + 0.5*(qd[2:J+2, 1:] + qd[2:J+2, :-1])
    Ref = phi[I]*Rq - AE
    if wall == "mirror":   # 10.1a: the wall enthalpy flux phi F_s stays in the wall-row e_f
        Ref[:, 0] -= phi[2:J+2, 2]*Fy[2:J+2, 1]/dy
        Ref[:, -1] += phi[2:J+2, K+1]*Fy[2:J+2, K+1]/dy
    # Poynting divergence of E_pe (Ez = 0) as efb_divS, and the option (b) wall booking
    F3x = Ey*0.5*(bz + np.roll(bz, -1, axis=0)); F3y = -Ex*0.5*(bz + np.roll(bz, -1, axis=1))
    divS = (F3x[2:J+2, 2:K+2] - F3x[1:J+1, 2:K+2])/dx + (F3y[2:J+2, 2:K+2] - F3y[2:J+2, 1:K+1])/dy
    Pw = np.zeros_like(divS)
    Pw[:, 0] = -F3y[2:J+2, 1]/dy; Pw[:, -1] = F3y[2:J+2, K+1]/dy
    return curl, Rq, Ref, divS, Pw
def fields(N, uniform_s, Lx=2*np.pi, Ly=2*np.pi):
    dx, dy = Lx/N, Ly/N
    x = (np.arange(N+4) - 1.5)*dx; y = (np.arange(N+4) - 1.5)*dy
    X, Y = np.meshgrid(x, y, indexing="ij")
    n = 1 + 0.3*np.cos(X)*np.cos(Y) + 0.1*np.sin(2*X)*np.cos(2*Y)
    s = 0.3*np.ones_like(n) if uniform_s else 0.3*(1 + 0.2*np.sin(X)*np.cos(Y) + 0.1*np.cos(2*X))
    bz = 0.5*np.sin(X)*np.cos(Y) + 0.2*np.cos(2*X + 0.5)
    for f in (n, s, bz): ghosts(f)
    return n, n*s, bz, dx, dy
def evolve(N, uniform_s, wall, T=1.0, cfl=0.2):
    n, q, bz, dx, dy = fields(N, uniform_s)
    dt = cfl*dx; nst = int(round(T/dt)); dt = T/nst
    A0, A1 = (0.0, 0.75, 1/3), (1.0, 0.25, 2/3)
    hA = dx*dy
    out = dict(rq_wall=0.0, rq_int=0.0, bat_wall=0.0, bat_int=0.0, poy=0.0, ref=0.0, scale=0.0)
    for it in range(nst):
        b0, q0 = bz.copy(), q.copy()
        for s in range(3):
            curl, Rq, Ref, divS, Pw = stage(n, q, bz, dx, dy, wall)
            out["rq_wall"] = max(out["rq_wall"], abs(Rq[:, [0, -1]]).max()); out["rq_int"] = max(out["rq_int"], abs(Rq[:, 1:-1]).max())
            out["bat_wall"] = max(out["bat_wall"], abs(curl[:, [0, -1]]).max()); out["bat_int"] = max(out["bat_int"], abs(curl[:, 1:-1]).max())
            sc = abs(Ref).sum()*hA + abs(divS).sum()*hA
            out["scale"] = max(out["scale"], sc)
            out["poy"] = max(out["poy"], abs((divS - Pw).sum()*hA)/sc)
            out["ref"] = max(out["ref"], abs(Ref.sum()*hA)/sc)
            bn = bz.copy(); qn = q.copy()
            bn[2:N+2, 2:N+2] = A0[s]*b0[2:N+2, 2:N+2] + A1[s]*(bz[2:N+2, 2:N+2] - dt*curl)
            qn[2:N+2, 2:N+2] = A0[s]*q0[2:N+2, 2:N+2] + A1[s]*(q[2:N+2, 2:N+2] + dt*Rq)
            ghosts(bn); ghosts(qn); bz, q = bn, qn
    sdev = abs(q/n/(q/n)[2:N+2, 2:N+2].mean() - 1)[2:N+2, 2:N+2].max()
    return nst, out, sdev
if __name__ == "__main__":
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    print(f"SSP-RK3, n frozen, t = 0..{T}, dt = 0.2 dx; max over all stages")
    print("wall    s_e      N  steps  |Rq| wall  |Rq| int   |curl| wall |curl| int  sum(divS-Pw)  sum(Ref)   max|s/<s>-1|")
    for uni in (True, False):
        for wall in ("zero", "mirror"):
            for N in (32, 64, 128):
                nst, o, sd = evolve(N, uni, wall, T)
                print(f"{wall:7s} {'uniform' if uni else 'varying'} {N:4d} {nst:5d}   {o['rq_wall']:.2e}  {o['rq_int']:.2e}  "
                      f"{o['bat_wall']:.2e}   {o['bat_int']:.2e}   {o['poy']:.1e}      {o['ref']:.1e}    {sd:.2e}")
