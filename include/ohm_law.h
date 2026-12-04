// NEW (2026-12-03): ohm_law.h -- Ohm's law E = -v x B + eta J + (d_i/rho_eff) J x B, composed from the per-term
// headers in the v0.2 order as one expression (bit-identical machine code to the v0.2 electric_field.cc).
// Electron pressure (E_pe = M^T G), hyper-resistivity and electron inertia are separate routines in src/ohm/.
#ifndef OHM_LAW_H
#define OHM_LAW_H
#include "ohm_ideal.h"
#include "ohm_resistivity.h"
#include "ohm_hall.h"
#define OHM_E_X(r, vx, vy, vz, Bx, By, Bz, Jx, Jy, Jz, eta, di) \
    (OHM_IDEAL_X(vy, vz, By, Bz) + OHM_RESISTIVE(eta, Jx) + OHM_HALL_X(di, r, Jy, Jz, By, Bz))
#define OHM_E_Y(r, vx, vy, vz, Bx, By, Bz, Jx, Jy, Jz, eta, di) \
    (OHM_IDEAL_Y(vx, vz, Bx, Bz) + OHM_RESISTIVE(eta, Jy) - OHM_HALL_Y(di, r, Jx, Jz, Bx, Bz))
#define OHM_E_Z(r, vx, vy, vz, Bx, By, Bz, Jx, Jy, Jz, eta, di) \
    (OHM_IDEAL_Z(vx, vy, Bx, By) + OHM_RESISTIVE(eta, Jz) + OHM_HALL_Z(di, r, Jx, Jy, Bx, By))
#endif
