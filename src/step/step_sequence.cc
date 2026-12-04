////////////////////////////////////////////////////////////////////////////////
//
// NEW (2026-10-31): INERTIA2d copy of src/2d/SD2/evolution_2d_SD2.cc with electron inertia.
//   d_e = parameters(8) (default 0). For d_e > 0 the EM state is the generalized field
//   B' = (1 - d_e^2 lap_h) B (faces Bp1_xf, Bp2_yf; cell Bpz), advanced by the same CT /
//   SSP-RK3 sub-cycle with E* = -v x B' + (di/rho) J x B' + eta J + E_hyper (J from B);
//   B is recovered after every stage by helmholtz_solve_walls. Uniform-n inertia, ion
//   vorticity dropped (tools/design/electron_inertia.md). For d_e = 0 every operation is
//   the original one, so INERTIA2d at d_e = 0 is bit-identical to MHD2d.
//   This file defines CENTPACK::evolution_2d_SD2 and replaces SD2/evolution_2d_SD2.o in
//   the INERTIA2d build (Makefile target INERTIA2d_SD2).
//
// evolution_2d_SD2.cc — interleaved fluid / EM time step
//
// Fluid (rho, rho*v, energy) advances with the SSP-RK2 central scheme.
// B advances with a constrained-transport EM solver that sub-cycles on the
// whistler CFL. The EM sub-cycles are interleaved with the fluid RK stages:
//
//   Strang / Verlet splitting:
//   EM sub-cycle  0    -> dt/2   (rho, v frozen at t^n interface values)
//   fluid SSP-RK2 full dt        (B frozen at t^{n+1/2})
//   EM sub-cycle  dt/2 -> dt     (rho, v frozen at t^{n+1} interface values)
//   EM sub-cycles use SSP-RK3 (whistler-stable without upwind damping)
//
// un layout (8 components):
//   0 rho, 1-3 rho*v, 4-6 B (cell centered), 7 total energy
//   Fluid update touches 0-3 and 7 only. B is owned by the EM solver:
//   Bx, By live on faces (B1_xf, B2_yf) and are recovered to cell centers;
//   Bz lives in un(:,:,6) and is updated by a finite-volume EM flux.
//
// Face conventions:
//   B1_xf(j,k) : Bx on the east face of cell j   (x_{j+1/2}, y_k)
//   B2_yf(j,k) : By on the north face of cell k  (x_j, y_{k+1/2})
//
////////////////////////////////////////////////////////////////////////////////

// NEW (2026-12-03): + step_state.h
#include "centpack_2d_SD2.h"
#include "step_state.h"
#include <cstdlib>
#include <sys/stat.h>   // NEW (2026-11-29): mkdir for PE_BAT
#include <cstdio>

// NEW (2026-11-06): REGEN2d (IHMHD2d through v0.2). For d_e > 0 the step uses Formulation B (energy-conserving electron inertia,
//   see README.md): the fluid evolves e_f = 1/2 rho v^2 + p/(gamma-1) with no field source, the EM
//   sub-steps hand the exact field-energy change to e_f cell by cell, and the momentum gets the
//   electron-inertia stress -div T_e, T_e = d_e^2 (J J - 1/2 J^2 I), so the force is J x B'. The total
//   energy sum e_f + 1/2 <B, B'> is conserved to round-off (EDRIFT=1 prints it every step).
//   The EM upwind speed includes c_whistler_inertia d_i|B| khat/(rho (1 + d_e^2 khat^2)), khat = pi/h
//   (parameters(9), default 0.5), and the EM time step includes the same speed.
//   d_e = 0 runs the original MHD2d step unchanged (bit-identical to CentPackL MHD2d with c_whistler = 0).
//   Opt-in diagnostics (environment): EDRIFT=1, EFB_LOG=1, EFB_CHECK=N (README.md).

void CENTPACK::evolution_2d_SD2(doublearray3d& un, doublearray3d& B1_xf, doublearray3d& B2_yf,
    const doublearray1d& lambda, const doublearray1d& mu,
    const doublearray1d& dx_cell, const doublearray1d& dx_interface,
    const doublearray1d& dy_cell, const doublearray1d& dy_interface,
    const double& alpha, const doublearray1d& parameters, const double& dt_fluid,
    doublearray1d& diss, const int& id, const int& p)
{
    // NEW (2026-12-03): StepState
    using namespace std;
    static StepState step_state;   // the persistent state (was 23 function statics)

    long j, k, l, J, K, L;
    J = un.getIndex1Size() - 4;
    K = un.getIndex2Size() - 4;
    L = un.getIndex3Size();

    const double eta    = parameters(2);
    const double di     = parameters(3);
    // upwind-dissipation scale factors for the EM flux (default 1 = unscaled)
    const long   n_par  = parameters.getIndex1Size();
    const double s_B    = (n_par > 4) ? parameters(4) : 1.0;   // Ez jumps -> Bx, By
    const double s_Bz   = (n_par > 5) ? parameters(5) : 1.0;   // Ey, -Ex jumps -> Bz
    const double eta_H  = (n_par > 6) ? parameters(6) : 0.0;   // hyperresistivity, E += -eta_H lap J
    // ORIGINAL (pre-2026-11-06):
    // const double c_whistler = (n_par > 7) ? parameters(7) : 0.0;   // whistler fraction in the EM upwinding speed
    // NEW (2026-11-06): the uncapped c_whistler option is removed (README.md); slot 7 is read but ignored
    const double c_whistler_removed = (n_par > 7) ? parameters(7) : 0.0;
    // ORIGINAL (pre-2026-12-01):
    // const bool   walls  = ((int) parameters(1) == 1);   // reconnection: conducting walls in y
    // NEW (2026-12-01): problem 10 (barotropic with walls, design 10.1 test) also has conducting walls in y
    const bool   walls  = ((int) parameters(1) == 1 || (int) parameters(1) == 10);
    const int    yw_J   = walls ? 3 : 0;                  // ghost-fill modes for boundary_conditions_ct
    const int    yw_Bx  = walls ? 1 : 0;
    const int    yw_By  = walls ? 2 : 0;
    // NEW (2026-10-31): electron skin depth (electron inertia), parameters(8), default 0 = MHD2d
    const double de     = (n_par > 8) ? parameters(8) : 0.0;
    // NEW (2026-11-06): c_whistler_inertia, parameters(9), d_e > 0 only (default 0.5 when par_count < 10)
    const double c_wi   = (de > 0.0) ? ((n_par > 9) ? parameters(9) : 0.5) : 0.0;
    {
        // NEW (2026-12-03): contents in StepState (step_state.h), same names
        bool& told = step_state.told;
        if (!told && id == 0)
        {
            if (c_whistler_removed != 0.0)
                printf("REGEN2d: WARNING parameters(7) = c_whistler = %g is ignored (the uncapped c_whistler option was removed)\n", c_whistler_removed);
            if (de > 0.0)
                printf("REGEN2d: c_whistler_inertia = %g%s\n", c_wi, (n_par > 9) ? "" : " (default; par_count < 10)");
            // NEW (2026-11-07): the EM step no longer includes the capped upwind speed
            if (de > 0.0 && c_wi > 0.5)
                printf("REGEN2d: WARNING c_whistler_inertia = %g: values above the tested 0.5 may need a smaller EM step.\n", c_wi);
        }
        told = true;
    }
    // NEW (2026-11-20): electron pressure (docs/pe_design.md). Te_Ti = parameters(10) > 0 switches it on and needs
    //   L = 9 (un(:,:,8) = n s_e, s_e = p_e/n^gamma); f_e = parameters(11) (default 1) = share of eta, eta_H heating to
    //   electrons. Off (Te_Ti = 0, L = 8) every operation is the v0.1 one.
    const double Te_Ti  = (n_par > 10) ? parameters(10) : 0.0;
    // ORIGINAL (pre-2026-11-29): f_e = parameters(11) was the electron share of both eta and eta_H heating
    // const double f_e    = (n_par > 11) ? parameters(11) : 1.0;
    // NEW (2026-11-29): Ohmic heating eta|J|^2 always goes to electrons; parameters(11) (same slot) is now f_eH, the
    //   electron share of the hyper-resistive heating only (default 1). Inputs with slot 11 = 1 are reproduced exactly;
    //   an old input with f_e < 1 now means f_eH < 1 with all Ohmic heating to electrons.
    const double f_eH   = (n_par > 11) ? parameters(11) : 1.0;
    const bool   pe_on  = (Te_Ti > 0.0);
    if ((pe_on && L != 9) || (!pe_on && L != 8))
    {
        if (id == 0) printf("REGEN2d: L = %ld with Te_Ti = %g; electron pressure needs L = 9 exactly when Te_Ti > 0\n", L, Te_Ti);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    // ORIGINAL (pre-2026-11-20):
    // // NEW (2026-11-06): Formulation B with the conservative fluid energy is the d_e > 0 scheme
    // const bool   efb    = (de > 0.0);
    // NEW (2026-11-20): Formulation B also carries electron pressure at d_e = 0
    const bool   efb    = (de > 0.0) || pe_on;
    doublearray3d* efb_edge = 0;   // edge E* export from C_flux_em, set during Formulation B sub-steps
    const int    hz_x   = walls ? HZ_NEU : HZ_PER;           // Helmholtz kind per component
    const int    hz_y   = walls ? HZ_DIR : HZ_PER;
    const int    hz_z   = walls ? HZ_NEU : HZ_PER;
    // const double cfl_em = 0.4;
    const double cfl_em = .2;

    // Fluid components updated by the central scheme (B = 4,5,6 excluded)
    // ORIGINAL (pre-2026-11-20):
    // const int n_fluid = 5;
    // const int fluid_comp[n_fluid] = {0, 1, 2, 3, 7};
    // NEW (2026-11-20): + n s_e (component 8) with electron pressure on
    const int n_fluid = pe_on ? 6 : 5;
    const int fluid_comp[6] = {0, 1, 2, 3, 7, 8};

    // ---------- fluid arrays ----------
    doublearray3d u_N(J+4,K+4,L), u_S(J+4,K+4,L), u_E(J+4,K+4,L), u_W(J+4,K+4,L);
    doublearray3d C0(J+4,K+4,L), C1(J+4,K+4,L);

    // ---------- frozen fluid state at interfaces ----------
    doublearray2d rho_N(J+4,K+4), rho_S(J+4,K+4), rho_E(J+4,K+4), rho_W(J+4,K+4);
    doublearray3d v_N(J+4,K+4,3), v_S(J+4,K+4,3), v_E(J+4,K+4,3), v_W(J+4,K+4,3);

    // ---------- EM arrays ----------
    doublearray3d Jc(J+4,K+4,3);
    doublearray3d B_N(J+4,K+4,3), B_S(J+4,K+4,3), B_E(J+4,K+4,3), B_W(J+4,K+4,3);
    doublearray3d J_N(J+4,K+4,3), J_S(J+4,K+4,3), J_E(J+4,K+4,3), J_W(J+4,K+4,3);
    doublearray3d E_N(J+4,K+4,3), E_S(J+4,K+4,3), E_E(J+4,K+4,3), E_W(J+4,K+4,3);
    doublearray2d Cx_em(J+4,K+4), Cy_em(J+4,K+4), Cz_em(J+4,K+4);
    doublearray1d lambda_em(J+4), mu_em(K+4);
    doublearray1d u_cell(L);
    
    doublearray2d Bx0(J+4,K+4), By0(J+4,K+4), Bz0(J+4,K+4);   // RK3 base state
    doublearray3d E_hyper(J+4,K+4,3);                           // -eta_H lap J on the CT lattice

    double t_em = 0.0;
    double dt_em = 0.0;

    // NEW (2026-10-31): electron inertia state, persistent across calls (B is frozen during the
    // fluid step, so B' carries over). Built from B on the first call with d_e > 0.
    // NEW (2026-12-03): contents in StepState (step_state.h), same names
    doublearray3d *&Bp1 = step_state.Bp1, *&Bp2 = step_state.Bp2, *&Bpz = step_state.Bpz, *&Bz_tmp = step_state.Bz_tmp,
                  *&un_p = step_state.un_p;
    doublearray3d *&Bp_N = step_state.Bp_N, *&Bp_S = step_state.Bp_S, *&Bp_E = step_state.Bp_E, *&Bp_W = step_state.Bp_W,
                  *&Jd_N = step_state.Jd_N, *&Jd_S = step_state.Jd_S, *&Jd_E = step_state.Jd_E, *&Jd_W = step_state.Jd_W;
    double &hx = step_state.hx, &hy = step_state.hy;
    if (de > 0.0 && Bp1 == 0)
    {
        // uniform mesh required by the FFT solve
        hx = dx_cell(2); hy = dy_cell(2);
        double dev = 0.0;
        for (j = 2; j < J+2; j++) dev = std::max(dev, std::fabs(dx_cell(j) - hx));
        for (k = 2; k < K+2; k++) dev = std::max(dev, std::fabs(dy_cell(k) - hy));
        if (dev > 1e-12*std::min(hx, hy))
        {
            if (id == 0) printf("INERTIA2d: d_e > 0 needs a uniform mesh\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        Bp1 = new doublearray3d(J+4,K+4,1);  Bp2 = new doublearray3d(J+4,K+4,1);
        Bpz = new doublearray3d(J+4,K+4,1);  Bz_tmp = new doublearray3d(J+4,K+4,1);
        un_p = new doublearray3d(J+4,K+4,L);
        Bp_N = new doublearray3d(J+4,K+4,3); Bp_S = new doublearray3d(J+4,K+4,3);
        Bp_E = new doublearray3d(J+4,K+4,3); Bp_W = new doublearray3d(J+4,K+4,3);
        Jd_N = new doublearray3d(J+4,K+4,3); Jd_S = new doublearray3d(J+4,K+4,3);
        Jd_E = new doublearray3d(J+4,K+4,3); Jd_W = new doublearray3d(J+4,K+4,3);
        for (j = 0; j < J+4; j++)
            for (k = 0; k < K+4; k++)
            {
                (*Bp1)(j,k,0) = (*Bp2)(j,k,0) = (*Bpz)(j,k,0) = 0.0;
                (*Bz_tmp)(j,k,0) = un(j,k,6);
            }
        boundary_conditions_ct(B1_xf, id, p, yw_Bx);
        boundary_conditions_ct(B2_yf, id, p, yw_By);
        boundary_conditions_ct(*Bz_tmp, id, p, yw_Bx);       // Bz: cell-centred, even at walls
        helmholtz_apply_walls(B1_xf, 0, *Bp1, 0, hz_x, de, hx, hy);
        helmholtz_apply_walls(B2_yf, 0, *Bp2, 0, hz_y, de, hx, hy);
        helmholtz_apply_walls(*Bz_tmp, 0, *Bpz, 0, hz_z, de, hx, hy);
        boundary_conditions_ct(*Bp1, id, p, yw_Bx);
        boundary_conditions_ct(*Bp2, id, p, yw_By);
        boundary_conditions_ct(*Bpz, id, p, yw_Bx);
        if (id == 0) printf("INERTIA2d: electron inertia on, d_e = %g (d_e/dx = %.2f)\n", de, de/hx);
    }

    // NEW (2026-11-20): electron-pressure edge field (frozen with rho, v during an EM half step), face J and rates
    // NEW (2026-12-03): contents in StepState (step_state.h), same names
    doublearray3d *&Epe = step_state.Epe;
    double &pe_src_cum = step_state.pe_src_cum;     // cumulative sum of the entropy source x dA (rank-local)
    double &pe_wall_cum = step_state.pe_wall_cum;   // cumulative n s_e change from the Hall transport x dA (y walls)
    long &pe_src_neg = step_state.pe_src_neg;       // cells where the source was negative (must stay 0)
    doublearray2d *&PJx = step_state.PJx, *&PJy = step_state.PJy, *&Prs = step_state.Prs, *&Pre = step_state.Pre,
                  *&eQe = step_state.eQe;
    doublearray2d *&eDH = step_state.eDH, *&eDs = step_state.eDs;
    bool &pe_nobat = step_state.pe_nobat;
    doublearray2d *&eHq0 = step_state.eHq0, *&eHf = step_state.eHf;
    const double gam_e = parameters(0);
    if (pe_on && Epe == 0)
    {
        double dev = 0.0;
        for (j = 2; j < J+2; j++) dev = std::max(dev, std::fabs(dx_cell(j) - dx_cell(2)));
        for (k = 2; k < K+2; k++) dev = std::max(dev, std::fabs(dy_cell(k) - dy_cell(2)));
        if (dev > 1e-12*std::min(dx_cell(2), dy_cell(2)))
        {
            if (id == 0) printf("REGEN2d: electron pressure needs a uniform mesh\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        Epe = new doublearray3d(J+4,K+4,3);
        PJx = new doublearray2d(J+4,K+4); PJy = new doublearray2d(J+4,K+4);
        Prs = new doublearray2d(J+4,K+4); Pre = new doublearray2d(J+4,K+4); eQe = new doublearray2d(J+4,K+4);
        for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*eQe)(j,k) = 0.0;
        eDH = new doublearray2d(J+4,K+4); eDs = new doublearray2d(J+4,K+4);
        for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*eDH)(j,k) = (*eDs)(j,k) = 0.0;
        // NEW (2026-11-29): design 9.2, n s_e at the sub-step start and the e_f Hall-transport accumulator
        eHq0 = new doublearray2d(J+4,K+4); eHf = new doublearray2d(J+4,K+4);
        for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*eHq0)(j,k) = (*eHf)(j,k) = 0.0;
        // ORIGINAL (pre-2026-11-29):
        // if (id == 0) printf("IHMHD2d: electron pressure on, Te_Ti = %g, f_e = %g\n", Te_Ti, f_e);
        // NEW (2026-11-29):
        if (id == 0) printf("REGEN2d: electron pressure on, Te_Ti = %g, Ohmic heating to electrons, f_eH = %g\n", Te_Ti, f_eH);
        // NEW (2026-11-29): PE_BAT=1 (environment) accumulates the battery source -int curl(E_pe) dt; diagnostic only
        // NEW (2026-12-01): PE_NOBAT=1 (environment) removes the battery part of E_pe for twin runs; off by default
        pe_nobat = (getenv("PE_NOBAT") != 0);
        if (pe_nobat && id == 0) printf("REGEN2d: PE_NOBAT on, battery part of E_pe removed (gradient part only)\n");
        if (getenv("PE_BAT"))
        {
            pe_bat_field = new doublearray2d(J+4,K+4);
            for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*pe_bat_field)(j,k) = 0.0;
            mkdir("bat_files", 0755);
            if (id == 0) printf("REGEN2d: PE_BAT on, battery source written to bat_files\n");
        }
    }

    // NEW (2026-12-03): the context for the moved code (step_state.h)
    StepCtx ctx{un, B1_xf, B2_yf, lambda, mu, dx_cell, dx_interface, dy_cell, dy_interface, alpha, parameters,
                dt_fluid, diss, id, p, j, k, l, J, K, L, eta, di, n_par, s_B, s_Bz, eta_H, walls, yw_J, yw_Bx, yw_By,
                de, c_wi, Te_Ti, f_eH, pe_on, efb, efb_edge, hz_x, hz_y, hz_z, cfl_em, n_fluid, fluid_comp, u_N, u_S,
                u_E, u_W, C0, C1, rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W, Jc, B_N, B_S, B_E, B_W, J_N, J_S,
                J_E, J_W, E_N, E_S, E_E, E_W, Cx_em, Cy_em, Cz_em, lambda_em, mu_em, u_cell, Bx0, By0, Bz0, E_hyper,
                t_em, dt_em, gam_e, step_state.Bp1, step_state.Bp2, step_state.Bpz, step_state.Bz_tmp,
                step_state.un_p, step_state.Bp_N, step_state.Bp_S, step_state.Bp_E, step_state.Bp_W, step_state.Jd_N,
                step_state.Jd_S, step_state.Jd_E, step_state.Jd_W, step_state.hx, step_state.hy, step_state.Epe,
                step_state.pe_src_cum, step_state.pe_wall_cum, step_state.pe_src_neg, step_state.PJx, step_state.PJy,
                step_state.Prs, step_state.Pre, step_state.eQe, step_state.eDH, step_state.eDs, step_state.pe_nobat,
                step_state.eHq0, step_state.eHf, step_state.efb_check, step_state.efb_log, step_state.efb_nsub,
                step_state.efb_sQ, step_state.efb_sJE, step_state.efb_sR, step_state.eE, step_state.eB0,
                step_state.eBs, step_state.eBps, step_state.eBd, step_state.eCd, step_state.eT, step_state.eZ,
                step_state.eDiv, step_state.eW0, step_state.eQ, step_state.eJE, step_state.eWd, step_state.eDm,
                {yw_Bx, yw_By, yw_Bx}};

    // ------------------------------------------------------------------------
    // J = curl B on the interior; ghosts filled by y-boundary (periodic or wall) / MPI-x exchange
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): moved unchanged to StepCtx::compute_J (em_subcycle.cc); forwarder
    auto compute_J = [&]() { ctx.compute_J(); };

    // ------------------------------------------------------------------------
    // Pull rho and v from the fluid reconstruction; frozen during a sub-cycle
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): moved unchanged to StepCtx::freeze_fluid (em_subcycle.cc); forwarder
    auto freeze_fluid = [&]() { ctx.freeze_fluid(); };

    // ------------------------------------------------------------------------
    // EM right-hand side: Cx_em, Cy_em, Cz_em from the current B and frozen rho, v
    // (lambda_em, mu_em must already hold dt_em/dx, dt_em/dy)
    // w = the stage's SSP-RK3 weight; diss accumulates w*dt_em times the stage's
    //   (0) Ohmic   sum eta |Jc|^2 dA
    //   (1) Hyper   sum eta_H J.(-lap J) dA  (= eta_H sum |grad_h J|^2 dA)
    //   (2) Lorentz sum v.(Jc x B) dA        (magnetic -> kinetic work)
    // over owned cells (rank-local; reduced at output). Diagnostics only.
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): moved unchanged to StepCtx::em_rhs (em_subcycle.cc); forwarder
    auto em_rhs = [&](double w) { ctx.em_rhs(w); };

    // ------------------------------------------------------------------------
    // SSP-RK stage:  B <- a0 * B0 + a1 * (B + C)     (each stage is a CT update,
    // so div B is preserved exactly), then ghosts and cell-centered Bx, By
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): moved unchanged to StepCtx::em_stage (em_subcycle.cc); forwarder
    auto em_stage = [&](double a0, double a1) { ctx.em_stage(a0, a1); };

    // ------------------------------------------------------------------------
    // NEW (2026-11-06): Formulation B (d_e > 0).
    //   EM sub-step: total energy E = e_f + w, w per cell = 1/2 B.B' (face products split half-and-half
    //     to the cells); E^{n+1} = E^n - dt_em sum_i b_i A[div (S_i + 1/2 d_e^2 G_i)], S = E* x B from the exact
    //     edge E* of C_flux_em, G = (bdot grad b - b grad bdot) on each B lattice, bdot_i from the Shu-Osher
    //     stage algebra; so e_f += -dt_em sum_i b_i A[div F_i] - (w^{n+1} - w^n) per cell (exact by construction).
    //   Fluid step: e_f has no source; momentum += -div T_e, T_e = d_e^2 (J J - 1/2 J^2 I), compact J averaged
    //     to the fluid faces, so the force is J x B'.
    //   EFB_CHECK=N (environment): for the first N EM sub-steps print the per-cell exchange check
    //     Q - [dt sum b_i A(J_i.E_i) + R_RK], R_RK = -(dw - dt sum b_i wdot_i), wdot_i = A[1/2(bdot.B'_i + B_i.Bdot'_i)].
    //   EFB_LOG=1 (environment): per fluid step, an EFB line with sum Q, sum dt b J.E, sum R_RK (x dA).
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): contents in StepState (step_state.h), same names
    if (!step_state.efb_env_read)   // read once, on the first call (as the static const initializers did)
    {
        step_state.efb_check = getenv("EFB_CHECK") ? atol(getenv("EFB_CHECK")) : 0;
        step_state.efb_log = getenv("EFB_LOG") != 0 || step_state.efb_check > 0;
        step_state.efb_env_read = true;
    }
    const long &efb_check = step_state.efb_check;
    const bool &efb_log = step_state.efb_log;
    long &efb_nsub = step_state.efb_nsub;
    double &efb_sQ = step_state.efb_sQ, &efb_sJE = step_state.efb_sJE, &efb_sR = step_state.efb_sR;   // rank-local, this fluid step
    doublearray3d *&eE = step_state.eE, *&eB0 = step_state.eB0, *&eBs = step_state.eBs, *&eBps = step_state.eBps,
                  *&eBd = step_state.eBd, *&eCd = step_state.eCd, *&eT = step_state.eT, *&eZ = step_state.eZ;
    doublearray2d *&eDiv = step_state.eDiv, *&eW0 = step_state.eW0, *&eQ = step_state.eQ, *&eJE = step_state.eJE,
                  *&eWd = step_state.eWd;
    if (efb && eE == 0)
    {
        doublearray3d** a3[8] = {&eE, &eB0, &eBs, &eBps, &eBd, &eCd, &eT, &eZ};
        for (int q = 0; q < 8; q++) *a3[q] = new doublearray3d(J+4, K+4, q == 7 ? 1 : 3);
        doublearray2d** a2[5] = {&eDiv, &eW0, &eQ, &eJE, &eWd};
        for (int q = 0; q < 5; q++) { *a2[q] = new doublearray2d(J+4, K+4);
            for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (**a2[q])(j,k) = 0.0; }
        for (int q = 0; q < 7; q++) for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) for (l = 0; l < 3; l++) (**a3[q])(j,k,l) = 0.0;
        if (id == 0) printf("REGEN2d: Formulation B on (d_e = %g), EFB_CHECK %ld, EFB_LOG %d\n", de, efb_check, (int) efb_log);
    }
    const int efb_yw[3] = {yw_Bx, yw_By, yw_Bx};
    // CT ghosts for each component of a 3-component lattice array (Bx: x-faces, By: y-faces, Bz: cells)
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_ct3 (energy_exchange.cc); forwarder
    auto efb_ct3 = [&](doublearray3d& T) { ctx.efb_ct3(T); };
    // snapshot of B (prime = false) or B' (prime = true; = B at d_e = 0) on the CT lattices
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_snap (energy_exchange.cc); forwarder
    auto efb_snap = [&](doublearray3d& T, bool prime) { ctx.efb_snap(T, prime); };
    // w per cell, (3): faces split half-and-half
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_w (energy_exchange.cc); forwarder
    auto efb_w = [&](const doublearray3d& B, const doublearray3d& P, long a, long b) { return ctx.efb_w(B, P, a, b); };
    // A[div S] per cell from B (3-comp, CT ghosts) and the edge E* (0 Ez nodes, 1 Ey x-faces, 2 Ex y-faces)
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_divS (energy_exchange.cc); forwarder
    auto efb_divS = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) { return ctx.efb_divS(B, E, a, b); };
    // A[J.E] per cell, compact J = C^T B on the E lattices
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_JE (energy_exchange.cc); forwarder
    auto efb_JE = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) { return ctx.efb_JE(B, E, a, b); };
    // A[div G(f, g)] per cell, G = (f grad g - g grad f) on each lattice (f = bdot, g = b)
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_divG (energy_exchange.cc); forwarder
    auto efb_divG = [&](const doublearray3d& Fd, const doublearray3d& G, long a, long b) { return ctx.efb_divG(Fd, G, a, b); };
    // direct quadratic-form rate A[1/2 (bdot.B' + B.Bdot')] per cell
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_wd (energy_exchange.cc); forwarder
    auto efb_wd = [&](const doublearray3d& Bd, const doublearray3d& P, const doublearray3d& B, const doublearray3d& Cd, long a, long b) { return ctx.efb_wd(Bd, P, B, Cd, a, b); };

    // one SSP-RK3 EM sub-step with the Formulation B energy exchange (replaces the three stage lines)
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_substep (energy_exchange.cc); forwarder
    auto efb_substep = [&]() { ctx.efb_substep(); };

    // ------------------------------------------------------------------------
    // EM sub-cycle: SSP-RK3 steps from the current t_em up to t_target
    // ------------------------------------------------------------------------
    // NEW (2026-12-03): moved unchanged to StepCtx::em_subcycle (em_subcycle.cc); forwarder
    auto em_subcycle = [&](double t_target) { ctx.em_subcycle(t_target); };

    // ========================================================================
    // Strang / Verlet splitting (symmetric, neutrally stable for Alfven waves):
    //   EM   0    -> dt/2   with rho, v frozen at t^n
    //   fluid RK2 full dt   with B frozen at t^{n+1/2}
    //   EM   dt/2 -> dt     with rho, v frozen at t^{n+1}
    // (the old interleaving had |amplification| > 1 for every k: growth ~ k^2 dt / 8)
    // ========================================================================

    // ORIGINAL (pre-2026-11-06): the step sequence below, now with the Formulation B calls for d_e > 0
    // // ---- EM half step 1: v at t^n ----
    // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    // freeze_fluid();
    // em_subcycle(0.5*dt_fluid);
    //
    // // ---- fluid RK2, B frozen at t^{n+1/2} ----
    // compute_J();
    // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    // C_flux_2d_SD2(u_N, u_S, u_E, u_W, lambda, mu, parameters, Jc, C0);
    // for (int n = 0; n < n_fluid; n++)
    // {
    //     l = fluid_comp[n];
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //             un(j,k,l) += C0(j,k,l);
    // }
    // boundary_conditions(un, parameters, id, p);
    //
    // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    // C_flux_2d_SD2(u_N, u_S, u_E, u_W, lambda, mu, parameters, Jc, C1);   // same Jc: B unchanged
    // for (int n = 0; n < n_fluid; n++)
    // {
    //     l = fluid_comp[n];
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //             un(j,k,l) += 0.5*(C1(j,k,l) - C0(j,k,l));
    // }
    // boundary_conditions(un, parameters, id, p);
    //
    // // ---- EM half step 2: v at t^{n+1} ----
    // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    // freeze_fluid();
    // em_subcycle(dt_fluid);

    // NEW (2026-11-06): Formulation B helpers (d_e > 0). e_f = 1/2 rho v^2 + p/(gamma-1); slot 7 stays the total
    // energy E = e_f + 1/2|B|^2 (cell B) and is rebuilt from e_f after every fluid update and EM half step.
    const double gam_p = parameters(0);
    doublearray2d Pc(J+4,K+4), Pl(J+4,K+4), Ekeep(J+4,K+4), Et0(J+4,K+4);
    StepCtxE ctxe(ctx, gam_p, Pc, Pl, Ekeep, Et0, step_state);   // NEW (2026-12-03): step_state.h
    // NEW (2026-12-03): moved unchanged to StepCtxE::ef_c (energy_exchange.cc); forwarder
    auto ef_c = [&](long a, long b) { return ctxe.ef_c(a, b); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::setEf (energy_exchange.cc); forwarder
    auto setEf = [&](long a, long b, double e) { ctxe.setEf(a, b, e); };
    // e_f rate: d_t e_f + div[(e_f + p) v] = 0 (the field-fluid exchange is applied in the EM step); flux on the
    // SD2 interface states, central part Rc and LxF part Rl with the fluid spectral radius (as Hx/Hy_flux_2d_SD2)
    // NEW (2026-12-03): moved unchanged to StepCtxE::efl_rhs (energy_exchange.cc); forwarder
    auto efl_rhs = [&](doublearray2d& Rc, doublearray2d& Rl) { ctxe.efl_rhs(Rc, Rl); };
    // e_f is held through an EM half step (B changes, e_f does not), then the exchange of that half is added
    // NEW (2026-12-03): moved unchanged to StepCtxE::keep_ef (energy_exchange.cc); forwarder
    auto keep_ef = [&]() { ctxe.keep_ef(); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::restore_ef (energy_exchange.cc); forwarder
    auto restore_ef = [&]() { ctxe.restore_ef(); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_apply (energy_exchange.cc); forwarder
    auto efb_apply = [&]() { ctxe.efb_apply(); };
    // electron-inertia stress -div T_e, T_e = d_e^2 (J J - 1/2 |J|^2 I), compact J (C^T B) averaged to the fluid
    // faces; B is frozen in the fluid step, so one evaluation serves both Heun stages (x dt_fluid)
    // NEW (2026-12-03): contents in StepState (step_state.h), same names
    doublearray3d *&eDm = step_state.eDm;
    if (efb && eDm == 0) eDm = new doublearray3d(J+4, K+4, 3);
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_stress (energy_exchange.cc); forwarder
    auto efb_stress = [&]() { ctxe.efb_stress(); };

    // NEW (2026-11-29): PE_HALL_TEST=1 (debug entry, docs/pe_design.md 9.1): on the initial state, write per cell the
    // electron energy rate implied by the Hall flux of n s_e, A = n^{gamma-1} R_s/(gamma-1), and what e_f receives,
    // B = R_e + A[J.E_pe], with the solver's own routines (reconstruction_2d_SD2, pe_face_current, pe_fluid_rhs,
    // pe_edge_field, efb_JE on the E_pe part of the edge field), to hall_test_pNNN.txt; then stop. Used by
    // tests/test_pe_hall.sh on problem 7.
    // NEW (2026-12-03): moved unchanged to StepCtxE::pe_hall_test (diagnostics.cc)
    ctxe.pe_hall_test();

    // NEW (2026-11-06): step sequence; every efb branch is d_e > 0 only, so d_e = 0 is the original sequence
    // ---- EM half step 1: v at t^n ----
    reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    freeze_fluid();
    if (efb) keep_ef();
    em_subcycle(0.5*dt_fluid);
    if (efb) { restore_ef(); efb_apply(); }   // B changed, e_f did not; then e_f += exchange of this EM half

    // ---- fluid RK2, B frozen at t^{n+1/2} ----
    compute_J();
    reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    C_flux_2d_SD2(u_N, u_S, u_E, u_W, lambda, mu, parameters, Jc, C0);
    if (efb)   // J x B' = J x B + d_e^2 J x curl J as -div T_e; e_f0 and its rate from the same state
    {
        efb_stress();
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) for (l = 0; l < 3; l++) C0(j,k,l+1) += (*eDm)(j,k,l);
        efl_rhs(Pc, Pl);
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        { Ekeep(j,k) = ef_c(j,k); Et0(j,k) = Pc(j,k) + Pl(j,k); }
        // NEW (2026-11-20): Hall flux of n s_e and the electron enthalpy flux of e_f (B frozen: one face J per step)
        // ORIGINAL (2026-11-20 to 2026-11-29); NEW (2026-11-29): the Hall transport is in the EM sub-cycle (design 9.2)
        // if (pe_on)
        // {
        //     pe_face_current(un, dx_cell(2), dy_cell(2), walls ? 1 : 0, *PJx, *PJy);
        //     pe_fluid_rhs(u_N, u_S, u_E, u_W, *PJx, *PJy, gam_p, di, dx_cell(2), dy_cell(2), *Prs, *Pre);
        //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        //     { C0(j,k,8) += dt_fluid*(*Prs)(j,k); Et0(j,k) += (*Pre)(j,k); }
        // }
    }
    for (int n = 0; n < n_fluid; n++)
    {
        l = fluid_comp[n];
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
                un(j,k,l) += C0(j,k,l);
    }
    if (efb)   // e_f1 = e_f0 + dt R0
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) setEf(j, k, Ekeep(j,k) + dt_fluid*Et0(j,k));
    boundary_conditions(un, parameters, id, p);

    reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    C_flux_2d_SD2(u_N, u_S, u_E, u_W, lambda, mu, parameters, Jc, C1);   // same Jc: B unchanged
    if (efb)   // same stress (B frozen); e_f rate at the stage-1 state
    {
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) for (l = 0; l < 3; l++) C1(j,k,l+1) += (*eDm)(j,k,l);
        efl_rhs(Pc, Pl);
        // NEW (2026-11-20): electron Hall and enthalpy fluxes at the stage-1 state
        // ORIGINAL (2026-11-20 to 2026-11-29); NEW (2026-11-29): the Hall transport is in the EM sub-cycle (design 9.2)
        // if (pe_on)
        // {
        //     pe_fluid_rhs(u_N, u_S, u_E, u_W, *PJx, *PJy, gam_p, di, dx_cell(2), dy_cell(2), *Prs, *Pre);
        //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        //     { C1(j,k,8) += dt_fluid*(*Prs)(j,k); Pc(j,k) += (*Pre)(j,k); }
        // }
    }
    for (int n = 0; n < n_fluid; n++)
    {
        l = fluid_comp[n];
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
                un(j,k,l) += 0.5*(C1(j,k,l) - C0(j,k,l));
    }
    if (efb)   // Heun, e_f = e_f0 + dt/2 (R0 + R1)
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
            setEf(j, k, Ekeep(j,k) + 0.5*dt_fluid*(Et0(j,k) + Pc(j,k) + Pl(j,k)));
    boundary_conditions(un, parameters, id, p);

    // ---- EM half step 2: v at t^{n+1} ----
    reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    freeze_fluid();
    if (efb) keep_ef();
    em_subcycle(dt_fluid);
    if (efb) { restore_ef(); efb_apply(); }
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_log_line (diagnostics.cc)
    ctxe.efb_log_line();

    // NEW (2026-12-03): moved unchanged to StepCtxE::pe_diagnostics (diagnostics.cc)
    ctxe.pe_diagnostics();

    // NEW (2026-11-06): EDRIFT=1 (environment): total energy sum e_f + 1/2 <B, B'> per fluid step (B' = B at d_e = 0);
    // diagnostic only, it changes nothing in the solution
    // NEW (2026-12-03): moved unchanged to StepCtxE::edrift (diagnostics.cc)
    ctxe.edrift();
}
