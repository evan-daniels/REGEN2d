// NEW (2026-12-03): ohm_resistivity.h -- resistive term of Ohm's law, E = eta J (one component)
// Expression macro so that eta*J fuses into the composed sum as in v0.2 (see ohm_ideal.h). The hyper-resistive
// term -eta_H lap J lives in src/ohm/hyper_resistivity.cc (its own CT-lattice routine).
#ifndef OHM_RESISTIVITY_H
#define OHM_RESISTIVITY_H
#define OHM_RESISTIVE(eta, Jc)  ((eta)*(Jc))
#endif
