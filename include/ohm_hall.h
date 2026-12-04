// NEW (2026-12-03): ohm_hall.h -- Hall term of Ohm's law, E = (d_i/rho_eff) J x B, rho_eff = max(rho, 0.1)
// Magnitudes as written in v0.2: x and z enter with +, y with - (ohm_law.h), i.e. (J x B)_y = -(Jx Bz - Jz Bx).
// Expression macros (see ohm_ideal.h).
#ifndef OHM_HALL_H
#define OHM_HALL_H
#define OHM_HALL_X(di, r, Jy, Jz, By, Bz)  ((di)*((Jy)*(Bz) - (Jz)*(By))/(r))
#define OHM_HALL_Y(di, r, Jx, Jz, Bx, Bz)  ((di)*((Jx)*(Bz) - (Jz)*(Bx))/(r))
#define OHM_HALL_Z(di, r, Jx, Jy, Bx, By)  ((di)*((Jx)*(By) - (Jy)*(Bx))/(r))
#endif
