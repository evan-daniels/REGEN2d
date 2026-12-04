#!/usr/bin/env python3
"""pe_dissipation.py RUN [RUN ...] -- dissipation budget by channel over a GEM run, with the ion / electron shares.

Channels (cumulative to the last energy_log line):
  Ohmic      energy_log column (resolved eta|J|^2)                      -> electrons
  Hyper      energy_log column (resolved eta_H |grad J|^2)              -> f_eH electrons, 1 - f_eH ions
  EM upwind  field-energy loss - Ohmic - Hyper - Lorentz                 -> ions (Formulation B books it to e_f)
             (field energy = W_mag + W_ekin; the residual also holds the J.E_pe exchange, reversible, not separated)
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


def budget(path):
    R = Run(path)
    E = R.energy_log()
    fe = read_param(path, "f_e")
    field = E["W_mag"] + E.get("W_ekin", 0.0*E["W_mag"])
    ohm, hyp, lor = E["Ohmic"][-1], E["Hyper"][-1], E["Lorentz"][-1]
    loss = field[0] - field[-1]
    up = loss - ohm - hyp - lor
    dkin = E["W_kin"][-1] - E["W_kin"][0]
    dth = E["W_th"][-1] - E["W_th"][0]
    # int p div v dA per frame
    pdv = []
    for n in range(len(R.t)):
        p, u1, u2 = R.field("p", n), R.field("u1", n), R.field("u2", n)
        if p.shape == (len(R.y), len(R.x)):
            dvx = np.gradient(u1, R.x, axis=1); dvy = np.gradient(u2, R.y, axis=0)
        else:
            dvx = np.gradient(u1, R.x, axis=0); dvy = np.gradient(u2, R.y, axis=1)
        pdv.append(np.sum(p*(dvx + dvy))*R.dx*R.dy)
    t = np.asarray(R.t, float)
    ipdv = np.trapezoid(pdv, t)
    fl = lor - dkin + ipdv
    return dict(name=os.path.basename(path.rstrip("/")), fe=fe, etaH=read_param(path, "eta_H"), ohm=ohm, hyp=hyp, up=up,
                fl=fl, lor=lor, dkin=dkin, dth=dth, ipdv=ipdv, loss=loss, t=E["t"][-1])


if __name__ == "__main__":
    for path in sys.argv[1:]:
        b = budget(path)
        tot = b["ohm"] + b["hyp"] + b["up"] + b["fl"]
        e = b["ohm"] + b["fe"]*b["hyp"]; i = tot - e
        print(f"== {b['name']}  (eta_H {b['etaH']}, f_eH {b['fe']}, to t = {b['t']:.1f})")
        print(f"   field-energy loss {b['loss']:.3f}  Lorentz {b['lor']:.3f}  dW_kin {b['dkin']:.3f}  dW_th {b['dth']:.3f}"
              f"  int p div v {b['ipdv']:.3f}")
        for nm, k, es in (("Ohmic", "ohm", 1.0), ("Hyper", "hyp", b["fe"]), ("EM upwind", "up", 0.0), ("fluid", "fl", 0.0)):
            print(f"   {nm:10s} {b[k]:8.3f}  ({100*b[k]/tot:5.1f} %)   electrons {es*b[k]:7.3f}  ions {(1-es)*b[k]:7.3f}")
        print(f"   total      {tot:8.3f}             electrons {e:7.3f}  ions {i:7.3f}  (electron share {100*e/tot:.1f} %)")
