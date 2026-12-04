// NEW (2026-12-03): ohm_ideal.h -- ideal term of Ohm's law, E = -v x B (REGEN2d, docs/regen_layout.md 3)
// Expression macros, not functions: ohm_law.h composes the terms into one expression so that clang contracts
// (fuses multiply-adds) exactly as in the v0.2 single expression. A function returning a double cannot be fused
// into the caller's sum, which changes bits (checked: 36 -> 24 fused ops in ohm_law.o).
#ifndef OHM_IDEAL_H
#define OHM_IDEAL_H
#define OHM_IDEAL_X(vy, vz, By, Bz)  (-((vy)*(Bz) - (vz)*(By)))
#define OHM_IDEAL_Y(vx, vz, Bx, Bz)  ( ((vx)*(Bz) - (vz)*(Bx)))
#define OHM_IDEAL_Z(vx, vy, Bx, By)  (-((vx)*(By) - (vy)*(Bx)))
#endif
