// NEW (2026-12-03): step_state.h -- persistent state of the time step (REGEN2d, docs/regen_layout.md 2)
// StepState holds what were the 23 function-static declarations of evolution_2d_SD2 (v0.2 evolution_inertia.cc),
// with the same names, types and initial values. One instance lives for the whole run (a static in
// evolution_2d_SD2), so the lifetime is unchanged: arrays are allocated on the first call that needs them.
#ifndef STEP_STATE_H
#define STEP_STATE_H
#include "centpack_2d_SD2.h"

namespace CENTPACK
{
struct StepState
{
    // start-up messages printed once (was: static bool told)
    bool told = false;
    // electron inertia, d_e > 0: B' on the CT lattices, scratch, B'/J' interface states, uniform mesh spacing
    doublearray3d *Bp1 = 0, *Bp2 = 0, *Bpz = 0, *Bz_tmp = 0, *un_p = 0;
    doublearray3d *Bp_N = 0, *Bp_S = 0, *Bp_E = 0, *Bp_W = 0, *Jd_N = 0, *Jd_S = 0, *Jd_E = 0, *Jd_W = 0;
    double hx = 0.0, hy = 0.0;
    // electron pressure: E_pe, cumulative budgets (rank-local), face J and rates, heating, hyper-resistive flux,
    // PE_NOBAT flag, design 9.2 n s_e base state and Hall-transport accumulator
    doublearray3d *Epe = 0;
    double pe_src_cum = 0.0;
    double pe_wall_cum = 0.0;
    long pe_src_neg = 0;
    doublearray2d *PJx = 0, *PJy = 0, *Prs = 0, *Pre = 0, *eQe = 0;
    doublearray2d *eDH = 0, *eDs = 0;
    bool pe_nobat = false;
    doublearray2d *eHq0 = 0, *eHf = 0;
    // Formulation B: EFB_CHECK / EFB_LOG (read from the environment once, on the first call), sub-step counter,
    // per-fluid-step sums, lattice scratch arrays, electron-inertia stress
    bool efb_env_read = false;
    long efb_check = 0;
    bool efb_log = false;
    long efb_nsub = 0;
    double efb_sQ = 0.0, efb_sJE = 0.0, efb_sR = 0.0;
    doublearray3d *eE = 0, *eB0 = 0, *eBs = 0, *eBps = 0, *eBd = 0, *eCd = 0, *eT = 0, *eZ = 0;
    doublearray2d *eDiv = 0, *eW0 = 0, *eQ = 0, *eJE = 0, *eWd = 0;
    doublearray3d *eDm = 0;
    // diagnostic clocks and step counter (EFB, PE, EDRIFT / ETOT17 lines)
    double t_e = 0.0;
    double t_pe = 0.0;
    double t_ed = 0.0;
    long n_ed = 0;
};
}
#endif
