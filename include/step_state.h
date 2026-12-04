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

// NEW (2026-12-03): StepCtx -- the context of one call of evolution_2d_SD2 for the code moved out of it.
// References, under the same names, to the arguments, the prologue constants, the per-call arrays (still
// allocated in evolution_2d_SD2, in the v0.2 order) and the StepState fields, so that each former lambda
// is a member function with its body unchanged. Built by brace-initialization in the member order.
struct StepCtx
{
    doublearray3d& un;
    doublearray3d& B1_xf;
    doublearray3d& B2_yf;
    const doublearray1d& lambda;
    const doublearray1d& mu;
    const doublearray1d& dx_cell;
    const doublearray1d& dx_interface;
    const doublearray1d& dy_cell;
    const doublearray1d& dy_interface;
    const double& alpha;
    const doublearray1d& parameters;
    const double& dt_fluid;
    doublearray1d& diss;
    const int& id;
    const int& p;
    long& j;
    long& k;
    long& l;
    long& J;
    long& K;
    long& L;
    const double& eta;
    const double& di;
    const long& n_par;
    const double& s_B;
    const double& s_Bz;
    const double& eta_H;
    const bool& walls;
    const int& yw_J;
    const int& yw_Bx;
    const int& yw_By;
    const double& de;
    const double& c_wi;
    const double& Te_Ti;
    const double& f_eH;
    const bool& pe_on;
    const bool& efb;
    doublearray3d*& efb_edge;
    const int& hz_x;
    const int& hz_y;
    const int& hz_z;
    const double& cfl_em;
    const int& n_fluid;
    const int (&fluid_comp)[6];
    doublearray3d& u_N;
    doublearray3d& u_S;
    doublearray3d& u_E;
    doublearray3d& u_W;
    doublearray3d& C0;
    doublearray3d& C1;
    doublearray2d& rho_N;
    doublearray2d& rho_S;
    doublearray2d& rho_E;
    doublearray2d& rho_W;
    doublearray3d& v_N;
    doublearray3d& v_S;
    doublearray3d& v_E;
    doublearray3d& v_W;
    doublearray3d& Jc;
    doublearray3d& B_N;
    doublearray3d& B_S;
    doublearray3d& B_E;
    doublearray3d& B_W;
    doublearray3d& J_N;
    doublearray3d& J_S;
    doublearray3d& J_E;
    doublearray3d& J_W;
    doublearray3d& E_N;
    doublearray3d& E_S;
    doublearray3d& E_E;
    doublearray3d& E_W;
    doublearray2d& Cx_em;
    doublearray2d& Cy_em;
    doublearray2d& Cz_em;
    doublearray1d& lambda_em;
    doublearray1d& mu_em;
    doublearray1d& u_cell;
    doublearray2d& Bx0;
    doublearray2d& By0;
    doublearray2d& Bz0;
    doublearray3d& E_hyper;
    double& t_em;
    double& dt_em;
    const double& gam_e;
    doublearray3d*& Bp1;
    doublearray3d*& Bp2;
    doublearray3d*& Bpz;
    doublearray3d*& Bz_tmp;
    doublearray3d*& un_p;
    doublearray3d*& Bp_N;
    doublearray3d*& Bp_S;
    doublearray3d*& Bp_E;
    doublearray3d*& Bp_W;
    doublearray3d*& Jd_N;
    doublearray3d*& Jd_S;
    doublearray3d*& Jd_E;
    doublearray3d*& Jd_W;
    double& hx;
    double& hy;
    doublearray3d*& Epe;
    double& pe_src_cum;
    double& pe_wall_cum;
    long& pe_src_neg;
    doublearray2d*& PJx;
    doublearray2d*& PJy;
    doublearray2d*& Prs;
    doublearray2d*& Pre;
    doublearray2d*& eQe;
    doublearray2d*& eDH;
    doublearray2d*& eDs;
    bool& pe_nobat;
    doublearray2d*& eHq0;
    doublearray2d*& eHf;
    const long& efb_check;
    const bool& efb_log;
    long& efb_nsub;
    double& efb_sQ;
    double& efb_sJE;
    double& efb_sR;
    doublearray3d*& eE;
    doublearray3d*& eB0;
    doublearray3d*& eBs;
    doublearray3d*& eBps;
    doublearray3d*& eBd;
    doublearray3d*& eCd;
    doublearray3d*& eT;
    doublearray3d*& eZ;
    doublearray2d*& eDiv;
    doublearray2d*& eW0;
    doublearray2d*& eQ;
    doublearray2d*& eJE;
    doublearray2d*& eWd;
    doublearray3d*& eDm;
    const int efb_yw[3];
    // member functions (former lambdas of evolution_2d_SD2), by file
    void compute_J();   // em_subcycle.cc
    void freeze_fluid();   // em_subcycle.cc
    void em_rhs(double w);   // em_subcycle.cc
    void em_stage(double a0, double a1);   // em_subcycle.cc
    void efb_ct3(doublearray3d& T);   // energy_exchange.cc
    void efb_snap(doublearray3d& T, bool prime);   // energy_exchange.cc
    double efb_w(const doublearray3d& B, const doublearray3d& P, long a, long b);   // energy_exchange.cc
    double efb_divS(const doublearray3d& B, const doublearray3d& E, long a, long b);   // energy_exchange.cc
    double efb_JE(const doublearray3d& B, const doublearray3d& E, long a, long b);   // energy_exchange.cc
    double efb_divG(const doublearray3d& Fd, const doublearray3d& G, long a, long b);   // energy_exchange.cc
    double efb_wd(const doublearray3d& Bd, const doublearray3d& P, const doublearray3d& B, const doublearray3d& Cd, long a, long b);   // energy_exchange.cc
    void efb_substep();   // energy_exchange.cc
    void em_subcycle(double t_target);   // em_subcycle.cc
    // @MEMBERS@
};

// NEW (2026-12-03): StepCtxE -- StepCtx plus the Formulation B fluid-step arrays and constant declared later in
// evolution_2d_SD2 (gam_p, Pc, Pl, Ekeep, Et0; still allocated there) and the StepState itself (diagnostic clocks).
struct StepCtxE : StepCtx
{
    const double& gam_p;
    doublearray2d& Pc;
    doublearray2d& Pl;
    doublearray2d& Ekeep;
    doublearray2d& Et0;
    StepState& step_state;
    StepCtxE(const StepCtx& c, const double& gam_p_, doublearray2d& Pc_, doublearray2d& Pl_, doublearray2d& Ekeep_,
             doublearray2d& Et0_, StepState& st_)
        : StepCtx(c), gam_p(gam_p_), Pc(Pc_), Pl(Pl_), Ekeep(Ekeep_), Et0(Et0_), step_state(st_) {}
    // member functions (former lambdas and diagnostic blocks of evolution_2d_SD2), by file
    double ef_c(long a, long b);   // energy_exchange.cc
    void setEf(long a, long b, double e);   // energy_exchange.cc
    void efl_rhs(doublearray2d& Rc, doublearray2d& Rl);   // energy_exchange.cc
    void keep_ef();   // energy_exchange.cc
    void restore_ef();   // energy_exchange.cc
    void efb_apply();   // energy_exchange.cc
    void efb_stress();   // energy_exchange.cc
    void pe_hall_test();   // diagnostics.cc
    void efb_log_line();   // diagnostics.cc
    void pe_diagnostics();   // diagnostics.cc
    void edrift();   // diagnostics.cc
    // @MEMBERS_E@
};
}
#endif
