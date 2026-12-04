#!/usr/bin/env python3
"""pe_dissipation.py RUN [RUN ...] -- dissipation budget by channel over a GEM run, with the ion / electron shares.

Channels (cumulative to the last energy_log line):
  Ohmic      energy_log column (resolved eta|J|^2)                      -> electrons
  Hyper      energy_log column (resolved eta_H |grad J|^2)              -> f_eH electrons, 1 - f_eH ions
  J.E_pe     int sum A[J^c.E_pe] dA dt + the 10.1 wall Poynting work     reversible field <-> fluid exchange
             (NEW 2026-12-03; E_pe, J^c and A[.] as the solver's pe_hall_stage, which calls pe_face_current; from the
             output frames, trapezoid in t; also from every other frame to estimate the cadence error)
  EM upwind  field-energy loss - Ohmic - Hyper - Lorentz - J.E_pe         -> ions (Formulation B books it to e_f)
             (field energy = W_mag + W_ekin)
  fluid      Lorentz - Delta W_kin + int int p div v dA dt               -> ions
             (kinetic energy lost to the fluid scheme beyond pressure work; p div v from the output frames, trapezoid in
             t, centred differences in space, so an estimate at the output interval)
Analysis only.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gem_load import Run


def read_param(path, key):
    L = open(os.path.join(path, "input")).read().split("\n")
    for i, l in enumerate(L):
        if l.startswith(key):
            return float(L[i + 1])
    return None


def mm(a, b):
    return 0.5*(np.sign(a) + np.sign(b))*np.minimum(abs(a), abs(b))


def pad(f):
    """Cell field (Nx, Ny) -> (J+4, K+4) with the solver's ghosts: x periodic, y even (conducting walls)."""
    J, K = f.shape
    a = np.empty((J+4, K+4)); a[2:J+2, 2:K+2] = f
    a[0], a[1], a[J+2], a[J+3] = a[J], a[J+1], a[2], a[3]
    a[:, 1], a[:, 0], a[:, K+2], a[:, K+3] = a[:, 2], a[:, 3], a[:, K+1], a[:, K]
    return a


def pe_exchange(n, q, bz, gamma, di, alpha, dx, dy):
    """Replica of pe_hall_stage (src/physics/electron_pressure.cc, design 9.2 / 10.1 / 10.1a, walls on). Returns
    sum A[J^c.E_pe] dA, the wall Poynting work of the 10.1 wall Ex (booked to e_f, option (b)), sum phi Rq dA,
    and sum Ref dA (zero to round-off: a self-check of the replica)."""
    n, q, b = pad(n), pad(q), pad(bz)
    J, K = n.shape[0] - 4, n.shape[1] - 4
    g1 = gamma - 1.0
    Z = lambda: np.zeros((J+4, K+4))
    BzN = Z(); BzN[:J+3, :K+3] = 0.25*(b[:J+3, :K+3] + b[1:J+4, :K+3] + b[:J+3, 1:K+4] + b[1:J+4, 1:K+4])
    Jx, Jy = Z(), Z()
    Jx[:J+3, 1:K+3] = (BzN[:J+3, 1:K+3] - BzN[:J+3, :K+2])/dy
    Jy[1:J+3, :K+3] = -(BzN[1:J+3, :K+3] - BzN[:J+2, :K+3])/dx
    c = (slice(1, J+3), slice(1, K+3))
    xp, xm = (slice(2, J+4), slice(1, K+3)), (slice(0, J+2), slice(1, K+3))
    yp, ym = (slice(1, J+3), slice(2, K+4)), (slice(1, J+3), slice(0, K+2))
    rec = {}
    for nm, u in (("n", n), ("q", q)):
        ux = mm(alpha*(u[xp] - u[c])/dx, mm((u[xp] - u[xm])/(2*dx), alpha*(u[c] - u[xm])/dx))
        uy = mm(alpha*(u[yp] - u[c])/dy, mm((u[yp] - u[ym])/(2*dy), alpha*(u[c] - u[ym])/dy))
        E, W, N, S = Z(), Z(), Z(), Z()
        E[c] = u[c] + 0.5*dx*ux; W[c] = u[c] - 0.5*dx*ux; N[c] = u[c] + 0.5*dy*uy; S[c] = u[c] - 0.5*dy*uy
        rec[nm] = (E, W, N, S)
    phi = Z(); phi[c] = n[c]**g1/g1
    (nE, nW, nN, nS), (qE, qW, qN, qS) = rec["n"], rec["q"]
    Fx, Gx, Fy, Gy = Z(), Z(), Z(), Z()
    jx, kx = slice(1, J+2), slice(1, K+3)
    sx = np.where(-di*Jx[jx, kx] >= 0, qE[jx, kx]/nE[jx, kx], qW[2:J+3, kx]/nW[2:J+3, kx])
    Fx[jx, kx] = -di*Jx[jx, kx]*sx; Gx[jx, kx] = -di*sx*(phi[2:J+3, kx] - phi[jx, kx])/dx
    jy, ky = slice(1, J+3), slice(1, K+2)
    sy = np.where(-di*Jy[jy, ky] >= 0, qN[jy, ky]/nN[jy, ky], qS[jy, 2:K+3]/nS[jy, 2:K+3])
    Fy[jy, ky] = -di*Jy[jy, ky]*sy; Gy[jy, ky] = -di*sy*(phi[jy, 2:K+3] - phi[jy, ky])/dy
    Gy[:, 1] = 0.0; Gy[:, K+1] = 0.0
    Ex, Ey = Z(), Z()
    Ey[1:J+2, 2:K+2] = 0.25*(Gy[1:J+2, 1:K+1] + Gy[1:J+2, 2:K+2] + Gy[2:J+3, 1:K+1] + Gy[2:J+3, 2:K+2])
    Ex[2:J+2, 1:K+2] = 0.25*(Gx[1:J+1, 1:K+2] + Gx[2:J+2, 1:K+2] + Gx[1:J+1, 2:K+3] + Gx[2:J+2, 2:K+3])
    Psi = Z(); Psi[c] = di*(q[c]/n[c])*phi[c]
    Ex[2:J+2, 1] = -(Psi[3:J+3, 2] - Psi[1:J+1, 2])/(2*dx)
    Ex[2:J+2, K+1] = -(Psi[3:J+3, K+1] - Psi[1:J+1, K+1])/(2*dx)
    qc = Z(); qd = Z()
    qc[1:J+2, 2:K+2] = -(b[2:J+3, 2:K+2] - b[1:J+2, 2:K+2])/dx*Ey[1:J+2, 2:K+2]
    qd[2:J+2, 1:K+2] = (b[2:J+2, 2:K+3] - b[2:J+2, 1:K+2])/dy*Ex[2:J+2, 1:K+2]
    I = (slice(2, J+2), slice(2, K+2))
    AE = 0.5*(qc[2:J+2, 2:K+2] + qc[1:J+1, 2:K+2]) + 0.5*(qd[2:J+2, 2:K+2] + qd[2:J+2, 1:K+1])
    Rq = -(Fx[2:J+2, 2:K+2] - Fx[1:J+1, 2:K+2])/dx - (Fy[2:J+2, 2:K+2] - Fy[2:J+2, 1:K+1])/dy
    Ref = phi[I]*Rq - AE
    Ref[:, 0] -= phi[2:J+2, 2]*Fy[2:J+2, 1]/dy
    Ref[:, -1] += phi[2:J+2, K+1]*Fy[2:J+2, K+1]/dy
    dA = dx*dy
    pw = np.sum(Ex[2:J+2, 1]*0.5*(b[2:J+2, 1] + b[2:J+2, 2]) - Ex[2:J+2, K+1]*0.5*(b[2:J+2, K+1] + b[2:J+2, K+2]))*dx
    return AE.sum()*dA, pw, (phi[I]*Rq).sum()*dA, Ref.sum()*dA, abs(phi[I]*Rq).sum()*dA


def tint(f, t, step=1):
    """Trapezoid over the frames, using every step-th frame (and the last one)."""
    idx = list(range(0, len(t), step))
    if idx[-1] != len(t) - 1:
        idx.append(len(t) - 1)
    return np.trapezoid(np.asarray(f)[idx], np.asarray(t)[idx])


def budget(path):
    R = Run(path)
    E = R.energy_log()
    fe = read_param(path, "f_e")
    field = E["W_mag"] + E.get("W_ekin", 0.0*E["W_mag"])
    ohm, hyp, lor = E["Ohmic"][-1], E["Hyper"][-1], E["Lorentz"][-1]
    loss = field[0] - field[-1]
    # ORIGINAL (2026-12-03, first version): up = loss - ohm - hyp - lor
    gam, di, alpha = read_param(path, "gamma"), read_param(path, "di"), read_param(path, "alpha")
    dkin = E["W_kin"][-1] - E["W_kin"][0]
    dth = E["W_th"][-1] - E["W_th"][0]
    # int p div v dA per frame
    pdv, pedv, ae, pw, prq, ref, rqs, we = [], [], [], [], [], [], [], []
    for n in range(len(R.t)):
        p, u1, u2 = R.field("p", n), R.field("u1", n), R.field("u2", n)
        rho, pe, bz = R.field("rho", n), R.field("pe", n), R.field("b3", n)
        a1, a2, a3, a4, a5 = pe_exchange(rho, pe*rho**(1.0 - gam), bz, gam, di, alpha, R.dx, R.dy)
        ae.append(a1); pw.append(a2); prq.append(a3); ref.append(a4); rqs.append(a5)
        we.append(np.sum(pe)/(gam - 1.0)*R.dx*R.dy)
        if p.shape == (len(R.y), len(R.x)):
            dvx = np.gradient(u1, R.x, axis=1); dvy = np.gradient(u2, R.y, axis=0)
        else:
            dvx = np.gradient(u1, R.x, axis=0); dvy = np.gradient(u2, R.y, axis=1)
        pdv.append(np.sum(p*(dvx + dvy))*R.dx*R.dy)
        pedv.append(np.sum(pe*(dvx + dvy))*R.dx*R.dy)
    t = np.asarray(R.t, float)
    ipdv = np.trapezoid(pdv, t)
    fl = lor - dkin + ipdv
    xch = tint(ae, t) + tint(pw, t)                 # field -> fluid through E_pe
    xch2 = tint(ae, t, 2) + tint(pw, t, 2)
    up = loss - ohm - hyp - lor - xch
    # electron energy: dW_e = Ohmic + f_eH Hyper + int sum phi Rq - int p_e div v (fluid compression)
    hall = tint(prq, t); hall2 = tint(prq, t, 2)
    ipedv = tint(pedv, t); ipedv2 = tint(pedv, t, 2)
    dwe = we[-1] - we[0]
    pred = ohm + fe*hyp + hall - ipedv; pred2 = ohm + fe*hyp + hall2 - ipedv2
    return dict(name=os.path.basename(path.rstrip("/")), fe=fe, etaH=read_param(path, "eta_H"), ohm=ohm, hyp=hyp, up=up,
                fl=fl, lor=lor, dkin=dkin, dth=dth, ipdv=ipdv, loss=loss, t=E["t"][-1],
                xch=xch, xch2=xch2, iae=tint(ae, t), ipw=tint(pw, t), hall=hall, hall2=hall2, ipedv=ipedv, ipedv2=ipedv2,
                dwe=dwe, pred=pred, pred2=pred2, refmax=np.nanmax(abs(np.asarray(ref))/np.where(np.asarray(rqs) > 0, np.asarray(rqs), np.nan)),
                upmin=None)


if __name__ == "__main__":
    for path in sys.argv[1:]:
        b = budget(path)
        # ORIGINAL (first version): tot = b["ohm"] + b["hyp"] + b["up"] + b["fl"]  (up then included J.E_pe)
        tot = b["ohm"] + b["hyp"] + b["up"] + b["fl"]   # irreversible heat; J.E_pe is reversible, listed apart
        e = b["ohm"] + b["fe"]*b["hyp"]; i = tot - e
        print(f"== {b['name']}  (eta_H {b['etaH']}, f_eH {b['fe']}, to t = {b['t']:.1f})")
        print(f"   field-energy loss {b['loss']:.3f}  Lorentz {b['lor']:.3f}  dW_kin {b['dkin']:.3f}  dW_th {b['dth']:.3f}"
              f"  int p div v {b['ipdv']:.3f}")
        print(f"   J.E_pe     {b['xch']:8.3f}  (A[J.E_pe] {b['iae']:.3f}, wall Poynting {b['ipw']:.3f}; every other frame"
              f" {b['xch2']:.3f}, diff {b['xch'] - b['xch2']:+.3f})   reversible, not heat")
        for nm, k, es in (("Ohmic", "ohm", 1.0), ("Hyper", "hyp", b["fe"]), ("EM upwind", "up", 0.0), ("fluid", "fl", 0.0)):
            print(f"   {nm:10s} {b[k]:8.3f}  ({100*b[k]/tot:5.1f} %)   electrons {es*b[k]:7.3f}  ions {(1-es)*b[k]:7.3f}")
        print(f"   total      {tot:8.3f}             electrons {e:7.3f}  ions {i:7.3f}  (electron share {100*e/tot:.1f} %)")
        print(f"   electron energy: dW_e {b['dwe']:.4f}  predicted {b['pred']:.4f} (every other frame {b['pred2']:.4f})"
              f"  = Ohmic + f Hyper {b['ohm'] + b['fe']*b['hyp']:.4f} + Hall sum phi Rq {b['hall']:.4f}"
              f" - p_e div v {b['ipedv']:.4f};  replica check max|sum Ref|/sum|phi Rq| {b['refmax']:.1e}")
