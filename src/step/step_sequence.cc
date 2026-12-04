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
        // ORIGINAL (v0.2):
        // static bool told = false;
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
    // ORIGINAL (v0.2):
    // static doublearray3d *Bp1 = 0, *Bp2 = 0, *Bpz = 0, *Bz_tmp = 0, *un_p = 0;
    // static doublearray3d *Bp_N = 0, *Bp_S = 0, *Bp_E = 0, *Bp_W = 0, *Jd_N = 0, *Jd_S = 0, *Jd_E = 0, *Jd_W = 0;
    // static double hx = 0.0, hy = 0.0;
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
    // ORIGINAL (v0.2):
    // static doublearray3d *Epe = 0;
    // static double pe_src_cum = 0.0;   // NEW (2026-11-21): cumulative sum of the entropy source x dA (rank-local)
    // static double pe_wall_cum = 0.0;  // NEW (2026-12-03): cumulative n s_e change from the Hall transport x dA (rank-local);
    // // the interior faces telescope (x periodic), so this is the flux through the y walls
    // static long pe_src_neg = 0;       // cells where the source was negative (must stay 0)
    // static doublearray2d *PJx = 0, *PJy = 0, *Prs = 0, *Pre = 0, *eQe = 0;
    // static doublearray2d *eDH = 0, *eDs = 0;   // NEW (2026-11-24): hyper-resistive energy flux divergence for e_f (design 3.1)
    // static bool pe_nobat = false;               // NEW (2026-12-01): PE_NOBAT twin runs
    // static doublearray2d *eHq0 = 0, *eHf = 0;  // NEW (2026-11-29): design 9.2 (see efb_substep)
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
    // ORIGINAL (v0.2):
    // auto compute_J = [&]()
    // {
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double dx = dx_cell(j), dy = dy_cell(k);
    //             Jc(j,k,0) =  (un(j,k+1,6) - un(j,k-1,6))/(2.0*dy);
    //             Jc(j,k,1) = -(un(j+1,k,6) - un(j-1,k,6))/(2.0*dx);
    //             Jc(j,k,2) =  (un(j+1,k,5) - un(j-1,k,5))/(2.0*dx)
    //                        - (un(j,k+1,4) - un(j,k-1,4))/(2.0*dy);
    //         }
    //     boundary_conditions_ct(Jc, id, p, yw_J);
    // };
    // NEW (2026-12-03): moved unchanged to StepCtx::compute_J (em_subcycle.cc); forwarder
    auto compute_J = [&]() { ctx.compute_J(); };

    // ------------------------------------------------------------------------
    // Pull rho and v from the fluid reconstruction; frozen during a sub-cycle
    // ------------------------------------------------------------------------
    // ORIGINAL (v0.2):
    // auto freeze_fluid = [&]()
    // {
    //     for (k = 1; k < K+3; k++)
    //         for (j = 1; j < J+3; j++)
    //         {
    //             rho_N(j,k) = u_N(j,k,0);  rho_S(j,k) = u_S(j,k,0);
    //             rho_E(j,k) = u_E(j,k,0);  rho_W(j,k) = u_W(j,k,0);
    //             for (l = 0; l < 3; l++)
    //             {
    //                 v_N(j,k,l) = u_N(j,k,l+1)/u_N(j,k,0);
    //                 v_S(j,k,l) = u_S(j,k,l+1)/u_S(j,k,0);
    //                 v_E(j,k,l) = u_E(j,k,l+1)/u_E(j,k,0);
    //                 v_W(j,k,l) = u_W(j,k,l+1)/u_W(j,k,0);
    //             }
    //         }
    //     // NEW (2026-11-20): E_pe from the cell n, n s_e at the freeze time
    //     // ORIGINAL (2026-11-20 to 2026-11-29):
    //     // if (pe_on) pe_edge_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
    //     // NEW (2026-11-29): E_pe = M^T G is recomputed per EM stage by pe_hall_stage (design 9.2), in efb_substep
    // };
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
    // ORIGINAL (v0.2):
    // auto em_rhs = [&](double w)
    // {
    //     compute_J();
    //     double ohm = 0.0, lor = 0.0, hyp = 0.0;
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double dA = dx_cell(j)*dy_cell(k);
    //             double jx = Jc(j,k,0), jy = Jc(j,k,1), jz = Jc(j,k,2);
    //             double bx = un(j,k,4), by = un(j,k,5), bz = un(j,k,6);
    //             double r  = un(j,k,0);
    //             ohm += eta*(jx*jx + jy*jy + jz*jz)*dA;
    //             lor += (un(j,k,1)*(jy*bz - jz*by) + un(j,k,2)*(jz*bx - jx*bz)
    //                   + un(j,k,3)*(jx*by - jy*bx))/r*dA;
    //         }
    //     if (eta_H > 0.0)
    //         hyp = hyper_em(B1_xf, B2_yf, un, dx_interface, dy_interface, eta_H, E_hyper);
    //     diss(0) += w*dt_em*ohm;
    //     diss(1) += w*dt_em*hyp;
    //     diss(2) += w*dt_em*lor;
    //
    //     // NEW (2026-10-31): d_e = 0 keeps the original calls unchanged (bit-identical to MHD2d)
    //     // ORIGINAL (pre-2026-11-20):
    //     // if (de == 0.0)
    //     // NEW (2026-11-20): d_e = 0 with electron pressure takes the branch below the original one
    //     if (de == 0.0 && !pe_on)
    //     {
    //     reconstruction_em(un, Jc, B1_xf, B2_yf, B_N, B_S, B_E, B_W,
    //                       J_N, J_S, J_E, J_W,
    //                       dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    //     electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
    //                    B_N, B_S, B_E, B_W, J_N, J_S, J_E, J_W,
    //                    E_N, E_S, E_E, E_W, di, eta);
    //     C_flux_em(rho_N, rho_S, rho_E, rho_W, B_N, B_S, B_E, B_W,
    //               E_N, E_S, E_E, E_W, lambda_em, mu_em,
    //               dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
    //               // ORIGINAL (pre-2026-11-06):
    //               // eta_H > 0.0 ? &E_hyper : 0, c_whistler);
    //               // NEW (2026-11-06): c_whistler removed (0 = the value of every CentPackL reference and paper run)
    //               eta_H > 0.0 ? &E_hyper : 0, 0.0);
    //     }
    //     // NEW (2026-11-20): d_e = 0, electron pressure on: the original operations plus E_pe and the edge export
    //     else if (de == 0.0)
    //     {
    //     reconstruction_em(un, Jc, B1_xf, B2_yf, B_N, B_S, B_E, B_W,
    //                       J_N, J_S, J_E, J_W,
    //                       dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    //     electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
    //                    B_N, B_S, B_E, B_W, J_N, J_S, J_E, J_W,
    //                    E_N, E_S, E_E, E_W, di, eta);
    //     C_flux_em(rho_N, rho_S, rho_E, rho_W, B_N, B_S, B_E, B_W,
    //               E_N, E_S, E_E, E_W, lambda_em, mu_em,
    //               dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
    //               eta_H > 0.0 ? &E_hyper : 0, 0.0, 0.0, 0.0, efb_edge, Epe);
    //     }
    //     else
    //     {
    //         // NEW (2026-10-31): E* = -v x B' + (di/rho) J x B' + eta J (+ E_hyper), J from B.
    //         // B' interface states from the same reconstruction applied to a copy of un whose
    //         // cell field (4..6) is B'; J states come from Jc (curl of B) unchanged. The LxF
    //         // upwinding in C_flux_em then acts on the jumps of the evolved variable B'.
    //         doublearray3d& up = *un_p;
    //         for (k = 0; k < K+4; k++)
    //             for (j = 0; j < J+4; j++)
    //                 for (l = 0; l < L; l++) up(j,k,l) = un(j,k,l);
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 up(j,k,4) = 0.5*((*Bp1)(j,k,0) + (*Bp1)(j-1,k,0));
    //                 up(j,k,5) = 0.5*((*Bp2)(j,k,0) + (*Bp2)(j,k-1,0));
    //                 up(j,k,6) = (*Bpz)(j,k,0);
    //             }
    //         boundary_conditions(up, parameters, id, p);
    //         reconstruction_em(up, Jc, *Bp1, *Bp2, *Bp_N, *Bp_S, *Bp_E, *Bp_W,
    //                           *Jd_N, *Jd_S, *Jd_E, *Jd_W,
    //                           dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    //         electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
    //                        *Bp_N, *Bp_S, *Bp_E, *Bp_W, *Jd_N, *Jd_S, *Jd_E, *Jd_W,
    //                        E_N, E_S, E_E, E_W, di, eta);
    //         C_flux_em(rho_N, rho_S, rho_E, rho_W, *Bp_N, *Bp_S, *Bp_E, *Bp_W,
    //                   E_N, E_S, E_E, E_W, lambda_em, mu_em,
    //                   dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
    //                   // ORIGINAL (pre-2026-11-06):
    //                   // eta_H > 0.0 ? &E_hyper : 0, c_whistler);
    //                   // NEW (2026-11-06): capped whistler upwind (c_whistler_inertia); edge E* exported for Formulation B
    //                   // ORIGINAL (pre-2026-11-20):
    //                   // eta_H > 0.0 ? &E_hyper : 0, 0.0, c_wi, de, efb_edge);
    //                   // NEW (2026-11-20): + E_pe (null when electron pressure is off)
    //                   eta_H > 0.0 ? &E_hyper : 0, 0.0, c_wi, de, efb_edge, pe_on ? Epe : 0);
    //     }
    // };
    // NEW (2026-12-03): moved unchanged to StepCtx::em_rhs (em_subcycle.cc); forwarder
    auto em_rhs = [&](double w) { ctx.em_rhs(w); };

    // ------------------------------------------------------------------------
    // SSP-RK stage:  B <- a0 * B0 + a1 * (B + C)     (each stage is a CT update,
    // so div B is preserved exactly), then ghosts and cell-centered Bx, By
    // ------------------------------------------------------------------------
    // ORIGINAL (v0.2):
    // auto em_stage = [&](double a0, double a1)
    // {
    //     // NEW (2026-10-31): d_e > 0 -- the CT stage acts on B', then B = (1 - d_e^2 lap_h)^-1 B'
    //     // per component (div B' = 0 by CT => div B = 0, design doc section 2.3)
    //     if (de > 0.0)
    //     {
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 (*Bp1)(j,k,0) = a0*Bx0(j,k) + a1*((*Bp1)(j,k,0) + Cx_em(j,k));
    //                 (*Bp2)(j,k,0) = a0*By0(j,k) + a1*((*Bp2)(j,k,0) + Cy_em(j,k));
    //                 (*Bpz)(j,k,0) = a0*Bz0(j,k) + a1*((*Bpz)(j,k,0) + Cz_em(j,k));
    //             }
    //         boundary_conditions_ct(*Bp1, id, p, yw_Bx);
    //         boundary_conditions_ct(*Bp2, id, p, yw_By);
    //         boundary_conditions_ct(*Bpz, id, p, yw_Bx);
    //
    //         helmholtz_solve_walls(*Bp1, 0, B1_xf, 0, hz_x, de, hx, hy, id, p);
    //         helmholtz_solve_walls(*Bp2, 0, B2_yf, 0, hz_y, de, hx, hy, id, p);
    //         helmholtz_solve_walls(*Bpz, 0, *Bz_tmp, 0, hz_z, de, hx, hy, id, p);
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //                 un(j,k,6) = (*Bz_tmp)(j,k,0);
    //
    //         boundary_conditions_ct(B1_xf, id, p, yw_Bx);
    //         boundary_conditions_ct(B2_yf, id, p, yw_By);
    //
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 un(j,k,4) = 0.5*(B1_xf(j,k,0) + B1_xf(j-1,k,0));
    //                 un(j,k,5) = 0.5*(B2_yf(j,k,0) + B2_yf(j,k-1,0));
    //             }
    //
    //         boundary_conditions(un, parameters, id, p);
    //         return;
    //     }
    //
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             B1_xf(j,k,0) = a0*Bx0(j,k) + a1*(B1_xf(j,k,0) + Cx_em(j,k));
    //             B2_yf(j,k,0) = a0*By0(j,k) + a1*(B2_yf(j,k,0) + Cy_em(j,k));
    //             un(j,k,6)    = a0*Bz0(j,k) + a1*(un(j,k,6)    + Cz_em(j,k));
    //         }
    //
    //     boundary_conditions_ct(B1_xf, id, p, yw_Bx);
    //     boundary_conditions_ct(B2_yf, id, p, yw_By);
    //
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             un(j,k,4) = 0.5*(B1_xf(j,k,0) + B1_xf(j-1,k,0));
    //             un(j,k,5) = 0.5*(B2_yf(j,k,0) + B2_yf(j,k-1,0));
    //         }
    //
    //     boundary_conditions(un, parameters, id, p);
    // };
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
    // ORIGINAL (v0.2):
    // static const long efb_check = getenv("EFB_CHECK") ? atol(getenv("EFB_CHECK")) : 0;
    // static const bool efb_log = getenv("EFB_LOG") != 0 || efb_check > 0;
    // static long efb_nsub = 0;
    // static double efb_sQ = 0.0, efb_sJE = 0.0, efb_sR = 0.0;      // rank-local, this fluid step
    // static doublearray3d *eE = 0, *eB0 = 0, *eBs = 0, *eBps = 0, *eBd = 0, *eCd = 0, *eT = 0, *eZ = 0;
    // static doublearray2d *eDiv = 0, *eW0 = 0, *eQ = 0, *eJE = 0, *eWd = 0;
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
    // ORIGINAL (v0.2):
    // auto efb_ct3 = [&](doublearray3d& T) {
    //     for (int c = 0; c < 3; c++)
    //     {
    //         for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*eZ)(j,k,0) = T(j,k,c);
    //         boundary_conditions_ct(*eZ, id, p, efb_yw[c]);
    //         for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) T(j,k,c) = (*eZ)(j,k,0);
    //     }
    // };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_ct3 (energy_exchange.cc); forwarder
    auto efb_ct3 = [&](doublearray3d& T) { ctx.efb_ct3(T); };
    // snapshot of B (prime = false) or B' (prime = true; = B at d_e = 0) on the CT lattices
    // ORIGINAL (v0.2):
    // auto efb_snap = [&](doublearray3d& T, bool prime) {
    //     bool pr = prime && de > 0.0;
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             T(j,k,0) = pr ? (*Bp1)(j,k,0) : B1_xf(j,k,0);
    //             T(j,k,1) = pr ? (*Bp2)(j,k,0) : B2_yf(j,k,0);
    //             T(j,k,2) = pr ? (*Bpz)(j,k,0) : un(j,k,6);
    //         }
    //     efb_ct3(T);
    // };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_snap (energy_exchange.cc); forwarder
    auto efb_snap = [&](doublearray3d& T, bool prime) { ctx.efb_snap(T, prime); };
    // w per cell, (3): faces split half-and-half
    // ORIGINAL (v0.2):
    // auto efb_w = [&](const doublearray3d& B, const doublearray3d& P, long a, long b) {
    //     return 0.25*(B(a-1,b,0)*P(a-1,b,0) + B(a,b,0)*P(a,b,0))
    //          + 0.25*(B(a,b-1,1)*P(a,b-1,1) + B(a,b,1)*P(a,b,1)) + 0.5*B(a,b,2)*P(a,b,2); };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_w (energy_exchange.cc); forwarder
    auto efb_w = [&](const doublearray3d& B, const doublearray3d& P, long a, long b) { return ctx.efb_w(B, P, a, b); };
    // A[div S] per cell from B (3-comp, CT ghosts) and the edge E* (0 Ez nodes, 1 Ey x-faces, 2 Ex y-faces)
    // ORIGINAL (v0.2):
    // auto efb_divS = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) {
    //     const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
    //     auto F1y = [&](long jj, long kk) { return  E(jj,kk,0)*0.5*(B(jj,kk,0) + B(jj,kk+1,0)); };
    //     auto F2x = [&](long jj, long kk) { return -E(jj,kk,0)*0.5*(B(jj,kk,1) + B(jj+1,kk,1)); };
    //     auto F3x = [&](long jj, long kk) { return  E(jj,kk,1)*0.5*(B(jj,kk,2) + B(jj+1,kk,2)); };
    //     auto F3y = [&](long jj, long kk) { return -E(jj,kk,2)*0.5*(B(jj,kk,2) + B(jj,kk+1,2)); };
    //     auto dX  = [&](long jj, long kk) { return (F1y(jj,kk) - F1y(jj,kk-1))/ddy; };
    //     auto dY  = [&](long jj, long kk) { return (F2x(jj,kk) - F2x(jj-1,kk))/ddx; };
    //     return 0.5*(dX(a-1,b) + dX(a,b)) + 0.5*(dY(a,b-1) + dY(a,b))
    //          + (F3x(a,b) - F3x(a-1,b))/ddx + (F3y(a,b) - F3y(a,b-1))/ddy; };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_divS (energy_exchange.cc); forwarder
    auto efb_divS = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) { return ctx.efb_divS(B, E, a, b); };
    // A[J.E] per cell, compact J = C^T B on the E lattices
    // ORIGINAL (v0.2):
    // auto efb_JE = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) {
    //     const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
    //     auto qa = [&](long jj, long kk) { return -(B(jj,kk+1,0) - B(jj,kk,0))/ddy*E(jj,kk,0); };
    //     auto qb = [&](long jj, long kk) { return  (B(jj+1,kk,1) - B(jj,kk,1))/ddx*E(jj,kk,0); };
    //     auto qc = [&](long jj, long kk) { return -(B(jj+1,kk,2) - B(jj,kk,2))/ddx*E(jj,kk,1); };
    //     auto qd = [&](long jj, long kk) { return  (B(jj,kk+1,2) - B(jj,kk,2))/ddy*E(jj,kk,2); };
    //     auto jX = [&](long jj, long kk) { return 0.5*(qa(jj,kk) + qa(jj,kk-1)); };
    //     auto jY = [&](long jj, long kk) { return 0.5*(qb(jj,kk) + qb(jj-1,kk)); };
    //     return 0.5*(jX(a-1,b) + jX(a,b)) + 0.5*(jY(a,b-1) + jY(a,b))
    //          + 0.5*(qc(a,b) + qc(a-1,b)) + 0.5*(qd(a,b) + qd(a,b-1)); };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_JE (energy_exchange.cc); forwarder
    auto efb_JE = [&](const doublearray3d& B, const doublearray3d& E, long a, long b) { return ctx.efb_JE(B, E, a, b); };
    // A[div G(f, g)] per cell, G = (f grad g - g grad f) on each lattice (f = bdot, g = b)
    // ORIGINAL (v0.2):
    // auto efb_divG = [&](const doublearray3d& Fd, const doublearray3d& G, long a, long b) {
    //     const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
    //     auto gx = [&](int c, long jj, long kk) { return (Fd(jj,kk,c)*G(jj+1,kk,c) - G(jj,kk,c)*Fd(jj+1,kk,c))/ddx; };
    //     auto gy = [&](int c, long jj, long kk) { return (Fd(jj,kk,c)*G(jj,kk+1,c) - G(jj,kk,c)*Fd(jj,kk+1,c))/ddy; };
    //     auto dl = [&](int c, long jj, long kk) { return (gx(c,jj,kk) - gx(c,jj-1,kk))/ddx + (gy(c,jj,kk) - gy(c,jj,kk-1))/ddy; };
    //     return 0.5*(dl(0,a-1,b) + dl(0,a,b)) + 0.5*(dl(1,a,b-1) + dl(1,a,b)) + dl(2,a,b); };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_divG (energy_exchange.cc); forwarder
    auto efb_divG = [&](const doublearray3d& Fd, const doublearray3d& G, long a, long b) { return ctx.efb_divG(Fd, G, a, b); };
    // direct quadratic-form rate A[1/2 (bdot.B' + B.Bdot')] per cell
    // ORIGINAL (v0.2):
    // auto efb_wd = [&](const doublearray3d& Bd, const doublearray3d& P, const doublearray3d& B, const doublearray3d& Cd, long a, long b) {
    //     auto v = [&](int c, long jj, long kk) { return 0.5*(Bd(jj,kk,c)*P(jj,kk,c) + B(jj,kk,c)*Cd(jj,kk,c)); };
    //     return 0.5*(v(0,a-1,b) + v(0,a,b)) + 0.5*(v(1,a,b-1) + v(1,a,b)) + v(2,a,b); };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_wd (energy_exchange.cc); forwarder
    auto efb_wd = [&](const doublearray3d& Bd, const doublearray3d& P, const doublearray3d& B, const doublearray3d& Cd, long a, long b) { return ctx.efb_wd(Bd, P, B, Cd, a, b); };

    // one SSP-RK3 EM sub-step with the Formulation B energy exchange (replaces the three stage lines)
    // ORIGINAL (v0.2):
    // auto efb_substep = [&]() {
    //     const double A0[3] = {0.0, 0.75, 1.0/3.0}, A1[3] = {1.0, 0.25, 2.0/3.0}, BW[3] = {1.0/6.0, 1.0/6.0, 2.0/3.0};
    //     doublearray3d& Pn = *eBps;
    //     efb_snap(*eB0, false);
    //     efb_snap(Pn, true);
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         { (*eW0)(j,k) = efb_w(*eB0, Pn, j, k); (*eDiv)(j,k) = 0.0; (*eJE)(j,k) = 0.0; (*eWd)(j,k) = 0.0; }
    //     // NEW (2026-11-29): design 9.2, n s_e base state of the sub-step
    //     if (pe_on) for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) (*eHq0)(j,k) = un(j,k,8);
    //     for (int s = 0; s < 3; s++)
    //     {
    //         efb_snap(*eBs, false);
    //         if (efb_log) efb_snap(Pn, true);
    //         // NEW (2026-11-29): design 9.2, E_pe = M^T G and the Hall rates from the stage Bz and n s_e (n frozen)
    //         if (pe_on) pe_hall_stage(un, gam_e, di, alpha, dx_cell(2), dy_cell(2), walls ? 1 : 0, *Epe, *Prs, *Pre);
    //         // NEW (2026-12-01): PE_NOBAT twin runs, the field sees only the gradient part of E_pe (no battery)
    //         if (pe_on && pe_nobat) pe_grad_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
    //         efb_edge = eE;
    //         em_rhs(BW[s]);
    //         efb_edge = 0;
    //         // NEW (2026-11-29): design 9.2, n s_e takes the same Shu-Osher stage as B (so the sub-step change is
    //         // dt_em sum_s b_s Rq_s), e_f accumulates dt_em b_s (phi Rq - A[J^c.E_pe]); PE_BAT per stage likewise.
    //         // em_stage below fills the ghosts of n s_e (boundary_conditions on un).
    //         if (pe_on)
    //         {
    //             for (k = 2; k < K+2; k++)
    //                 for (j = 2; j < J+2; j++)
    //                 {
    //                     (*eHf)(j,k) += BW[s]*dt_em*(*Pre)(j,k);
    //                     un(j,k,8) = A0[s]*(*eHq0)(j,k) + A1[s]*(un(j,k,8) + dt_em*(*Prs)(j,k));
    //                     pe_wall_cum += BW[s]*dt_em*(*Prs)(j,k)*dx_cell(j)*dy_cell(k);   // NEW (2026-12-03)
    //                 }
    //             if (pe_bat_field)
    //                 for (k = 2; k < K+2; k++)
    //                     for (j = 2; j < J+2; j++)
    //                     {
    //                         // ORIGINAL (2026-11-29):
    //                         // double ex_t = (walls && k == K+1) ? 0.0 : (*Epe)(j,k,0);
    //                         // double ex_b = (walls && k == 2) ? 0.0 : (*Epe)(j,k-1,0);
    //                         // NEW (2026-12-01): design 10.1, the wall edges carry the gradient part of E_pe
    //                         double ex_t = (*Epe)(j,k,0);
    //                         double ex_b = (*Epe)(j,k-1,0);
    //                         (*pe_bat_field)(j,k) += BW[s]*dt_em*(-((*Epe)(j,k,1) - (*Epe)(j-1,k,1))/dx_cell(j) + (ex_t - ex_b)/dy_cell(k));
    //                     }
    //         }
    //         if (efb_log)
    //         {
    //             for (k = 2; k < K+2; k++)
    //                 for (j = 2; j < J+2; j++)
    //                 { (*eCd)(j,k,0) = Cx_em(j,k)/dt_em; (*eCd)(j,k,1) = Cy_em(j,k)/dt_em; (*eCd)(j,k,2) = Cz_em(j,k)/dt_em; }
    //             efb_ct3(*eCd);
    //         }
    //         em_stage(A0[s], A1[s]);
    //         efb_snap(*eT, false);
    //         for (k = 0; k < K+4; k++)
    //             for (j = 0; j < J+4; j++)
    //                 for (l = 0; l < 3; l++)
    //                     (*eBd)(j,k,l) = ((*eT)(j,k,l) - A0[s]*(*eB0)(j,k,l) - A1[s]*(*eBs)(j,k,l))/(A1[s]*dt_em);
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 double d = efb_divS(*eBs, *eE, j, k);
    //                 if (de > 0.0) d += 0.5*de*de*efb_divG(*eBd, *eBs, j, k);
    //                 (*eDiv)(j,k) += BW[s]*d;
    //                 // NEW (2026-11-20): electron heating (eta, eta_H) from the stage field, design 3
    //                 if (pe_on)
    //                     // ORIGINAL (pre-2026-11-29):
    //                     // (*eQe)(j,k) += BW[s]*dt_em*f_e*pe_heat_cell(*eBs, eta, eta_H, dx_cell(2), dy_cell(2), j, k);
    //                     // NEW (2026-11-29): Ohmic all to electrons, hyper-resistive share f_eH. At f_eH = 1 the original
    //                     // single call (one fused rounding of the eta_H term; the split sum differs in the last bit)
    //                     if (f_eH == 1.0)
    //                         (*eQe)(j,k) += BW[s]*dt_em*pe_heat_cell(*eBs, eta, eta_H, dx_cell(2), dy_cell(2), j, k);
    //                     else
    //                         (*eQe)(j,k) += BW[s]*dt_em*(pe_heat_cell(*eBs, eta, 0.0, dx_cell(2), dy_cell(2), j, k)
    //                                                     + f_eH*pe_heat_cell(*eBs, 0.0, eta_H, dx_cell(2), dy_cell(2), j, k));
    //                 if (efb_log)
    //                 {
    //                     (*eJE)(j,k) += BW[s]*efb_JE(*eBs, *eE, j, k);
    //                     (*eWd)(j,k) += BW[s]*efb_wd(*eBd, Pn, *eBs, *eCd, j, k);
    //                 }
    //             }
    //         // NEW (2026-12-01): design 10.1 option (b). The gradient-part Ex on the wall edges would carry the Poynting
    //         // flux -Ex Bz out through the wall; the conductor's potential carries it back, so it is booked into the
    //         // wall-row e_f instead: e_f += dt_em b_s (wall part of efb_divS). eDiv keeps it, so the per-cell EFB check
    //         // is unchanged; the total (field + e_f) has no wall flux.
    //         if (pe_on && walls)
    //         {
    //             const double ddy = hy > 0.0 ? hy : dy_cell(2);
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 (*eHf)(j,2)   += BW[s]*dt_em*( (*eE)(j,1,2)*0.5*((*eBs)(j,1,2) + (*eBs)(j,2,2))/ddy);
    //                 (*eHf)(j,K+1) += BW[s]*dt_em*(-(*eE)(j,K+1,2)*0.5*((*eBs)(j,K+1,2) + (*eBs)(j,K+2,2))/ddy);
    //             }
    //         }
    //         // NEW (2026-11-24): hyper-resistive energy flux, e_f += dt_em b_s D (design 3.1)
    //         if (pe_on && eta_H > 0.0)
    //         {
    //             pe_hyper_flux_div(*eBs, eta_H, dx_cell(2), dy_cell(2), walls ? 1 : 0, *eDs);
    //             for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) (*eDH)(j,k) += BW[s]*dt_em*(*eDs)(j,k);
    //         }
    //     }
    //     // end of sub-step: exchange to e_f, per cell
    //     efb_snap(*eT, false);
    //     efb_snap(Pn, true);
    //     double rmax = 0.0, qmax = 0.0, rrmax = 0.0, sE = 0.0, sEa = 0.0, sQ = 0.0, sJE = 0.0, sR = 0.0;
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double dA = dx_cell(j)*dy_cell(k);
    //             double dw = efb_w(*eT, Pn, j, k) - (*eW0)(j,k);
    //             double dE = -dt_em*(*eDiv)(j,k);
    //             double Q  = dE - dw;
    //             (*eQ)(j,k) += Q;
    //             sE += dE*dA; sEa += fabs(dE)*dA; sQ += Q*dA;
    //             if (efb_log)
    //             {
    //                 double R = -(dw - dt_em*(*eWd)(j,k));
    //                 double res = Q - (dt_em*(*eJE)(j,k) + R);
    //                 rmax = std::max(rmax, fabs(res)); qmax = std::max(qmax, fabs(Q)); rrmax = std::max(rrmax, fabs(R));
    //                 sJE += dt_em*(*eJE)(j,k)*dA; sR += R*dA;
    //             }
    //         }
    //     efb_sQ += sQ; efb_sJE += sJE; efb_sR += sR;
    //     if (efb_nsub < efb_check)
    //     {
    //         double a[3] = {rmax, qmax, rrmax}, ga[3], b[5] = {sE, sEa, sQ, sJE, sR}, gb[5];
    //         MPI_Allreduce(a, ga, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    //         MPI_Allreduce(b, gb, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    //         if (id == 0)
    //             printf("EFBCHK sub %ld dt_em %.3e  cell: max|Q - dt bJE - R_RK|/max|Q| %.2e  max|R_RK|/max|Q| %.2e  "
    //                    "global: sum dE/sum|dE| %.2e  sum Q %+.6e  sum dt bJE %+.6e  sum R_RK %+.6e\n",
    //                    efb_nsub, dt_em, ga[0]/ga[1], ga[2]/ga[1], gb[0]/gb[1], gb[2], gb[3], gb[4]);
    //     }
    //     efb_nsub++;
    // };
    // NEW (2026-12-03): moved unchanged to StepCtx::efb_substep (energy_exchange.cc); forwarder
    auto efb_substep = [&]() { ctx.efb_substep(); };

    // ------------------------------------------------------------------------
    // EM sub-cycle: SSP-RK3 steps from the current t_em up to t_target
    // ------------------------------------------------------------------------
    // ORIGINAL (v0.2):
    // auto em_subcycle = [&](double t_target)
    // {
    //     int nsub = 0;
    //     while (t_em < t_target)
    //     {
    //         // --- whistler CFL, per cell, global min ---
    //         double dtp_em = 1.0e30;
    //         double rx, ry;
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 for (l = 0; l < L; l++) u_cell(l) = un(j,k,l);
    //                 spectral_radii_em(u_cell, dx_cell(j), dy_cell(k), di, rx, ry);
    //                 double rate = rx/dx_cell(j) + ry/dy_cell(k);
    //                 // NEW (2026-10-31): whistler capped at omega_ce by electron inertia:
    //                 // omega(k) = di|B| k^2 / (rho (1 + de^2 k^2)) at k^2 = khat^2_max = 4/dx^2 + 4/dy^2
    //                 if (de > 0.0)
    //                     rate /= 1.0 + de*de*(4.0/(dx_cell(j)*dx_cell(j)) + 4.0/(dy_cell(k)*dy_cell(k)));
    //                 // NEW (2026-11-06): + the c_whistler_inertia upwind speed c d_i|B| khat/(rho (1 + d_e^2 khat^2)) / h
    //                 // per direction, khat = pi/h (d_e > 0 only), at the same cfl_em
    //                 // ORIGINAL (pre-2026-11-07):
    //                 // if (de > 0.0 && c_wi > 0.0)
    //                 // {
    //                 //     double Bm = sqrt(u_cell(4)*u_cell(4) + u_cell(5)*u_cell(5) + u_cell(6)*u_cell(6)), rr = std::max(u_cell(0), 0.1);
    //                 //     for (int q = 0; q < 2; q++)
    //                 //     {
    //                 //         double h = q ? dy_cell(k) : dx_cell(j);
    //                 //         double kh = M_PI/h;
    //                 //         rate += c_wi*di*Bm*kh/(rr*(1.0 + de*de*kh*kh))/h;
    //                 //     }
    //                 // }
    //                 // NEW (2026-11-07): term removed from the EM step (no effect on results at 1/2x, 1x, 2x
    //                 // for c = 0.5; doubled wall time). The upwind speed stays in C_flux_em.
    //                 if (rate > 0.0)
    //                     dtp_em = std::min(dtp_em, cfl_em/rate);
    //                 // parabolic limit of the explicit 4th-order term (SSP-RK3 real-axis
    //                 // stability ~2.5; max eigenvalue of lap^2 on the 5-point lattice 64/h^4)
    //                 if (eta_H > 0.0)
    //                 {
    //                     double h = std::min(dx_cell(j), dy_cell(k));
    //                     // ORIGINAL (pre-2026-11-06):
    //                     // dtp_em = std::min(dtp_em, 2.5*h*h*h*h/(64.0*eta_H));
    //                     // NEW (2026-11-06): the eta_H term acts on B', so B relaxes at eta_H lam^2/(1 + d_e^2 lam),
    //                     // lam_max = 8/h^2; the factor 2.0 keeps |R_RK3| <= 1 together with |omega dt| <= 1
    //                     if (de > 0.0)
    //                         dtp_em = std::min(dtp_em, 2.0*(1.0 + 8.0*de*de/(h*h))*h*h*h*h/(64.0*eta_H));
    //                     else
    //                         dtp_em = std::min(dtp_em, 2.5*h*h*h*h/(64.0*eta_H));
    //                 }
    //             }
    //
    //         if (std::isnan(dtp_em) || std::isinf(dtp_em))
    //             MPI_Abort(MPI_COMM_WORLD, 1);
    //
    //         MPI_Allreduce(&dtp_em, &dt_em, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    //         dt_em = std::min(dt_em, t_target - t_em);   // land exactly on target
    //
    //         for (j = 2; j < J+2; j++) lambda_em(j) = dt_em/dx_cell(j);
    //         for (k = 2; k < K+2; k++) mu_em(k)     = dt_em/dy_cell(k);
    //
    //         // --- SSP-RK3 (Shu-Osher): stable for the imaginary whistler eigenvalues
    //         //     without upwind damping, |omega*dt_em| <= sqrt(3) ---
    //         for (k = 2; k < K+2; k++)
    //             for (j = 2; j < J+2; j++)
    //             {
    //                 Bx0(j,k) = B1_xf(j,k,0);
    //                 By0(j,k) = B2_yf(j,k,0);
    //                 Bz0(j,k) = un(j,k,6);
    //             }
    //         // NEW (2026-10-31): with d_e > 0 the RK3 base state is B'
    //         if (de > 0.0)
    //             for (k = 2; k < K+2; k++)
    //                 for (j = 2; j < J+2; j++)
    //                 {
    //                     Bx0(j,k) = (*Bp1)(j,k,0);
    //                     By0(j,k) = (*Bp2)(j,k,0);
    //                     Bz0(j,k) = (*Bpz)(j,k,0);
    //                 }
    //
    //         // (Butcher weights of this scheme, for the dissipation integrals: 1/6, 1/6, 2/3)
    //         // ORIGINAL (pre-2026-11-06):
    //         // em_rhs(1.0/6.0);  em_stage(0.0,     1.0);       // u1 = u0 + L(u0)
    //         // em_rhs(1.0/6.0);  em_stage(0.75,    0.25);      // u2 = 3/4 u0 + 1/4 (u1 + L(u1))
    //         // em_rhs(2.0/3.0);  em_stage(1.0/3.0, 2.0/3.0);   // u3 = 1/3 u0 + 2/3 (u2 + L(u2))
    //         // NEW (2026-11-06): d_e > 0 runs the same three stages through efb_substep (energy exchange)
    //         if (efb) efb_substep();
    //         else
    //         {
    //         em_rhs(1.0/6.0);  em_stage(0.0,     1.0);       // u1 = u0 + L(u0)
    //         em_rhs(1.0/6.0);  em_stage(0.75,    0.25);      // u2 = 3/4 u0 + 1/4 (u1 + L(u1))
    //         em_rhs(2.0/3.0);  em_stage(1.0/3.0, 2.0/3.0);   // u3 = 1/3 u0 + 2/3 (u2 + L(u2))
    //         }
    //
    //         // NEW (2026-11-29): PE_BAT, the E_pe part of Cz_em over this sub-step (E_pe frozen in the half step, so the
    //         // three SSP-RK3 stages integrate it exactly as dt_em x rate); wall y-faces carry no Ex, as in C_flux_em
    //         // ORIGINAL (2026-11-29, before design 9.2; E_pe now changes per stage, so PE_BAT accumulates in efb_substep):
    //         // if (pe_on && pe_bat_field)
    //         //     for (k = 2; k < K+2; k++)
    //         //         for (j = 2; j < J+2; j++)
    //         //         {
    //         //             double ex_t = (walls && k == K+1) ? 0.0 : (*Epe)(j,k,0);
    //         //             double ex_b = (walls && k == 2) ? 0.0 : (*Epe)(j,k-1,0);
    //         //             (*pe_bat_field)(j,k) += dt_em*(-((*Epe)(j,k,1) - (*Epe)(j-1,k,1))/dx_cell(j) + (ex_t - ex_b)/dy_cell(k));
    //         //         }
    //         nsub++;
    //         t_em += dt_em;
    //     }
    //
    //     if (id == 0) printf("  EM sub-steps: %d\n", nsub);
    //
    // };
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
    // ORIGINAL (v0.2):
    // auto ef_c = [&](long a, long b) { return un(a,b,7) - 0.5*(un(a,b,4)*un(a,b,4) + un(a,b,5)*un(a,b,5) + un(a,b,6)*un(a,b,6)); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::ef_c (energy_exchange.cc); forwarder
    auto ef_c = [&](long a, long b) { return ctxe.ef_c(a, b); };
    // ORIGINAL (v0.2):
    // auto setEf = [&](long a, long b, double e) { un(a,b,7) = e + 0.5*(un(a,b,4)*un(a,b,4) + un(a,b,5)*un(a,b,5) + un(a,b,6)*un(a,b,6)); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::setEf (energy_exchange.cc); forwarder
    auto setEf = [&](long a, long b, double e) { ctxe.setEf(a, b, e); };
    // e_f rate: d_t e_f + div[(e_f + p) v] = 0 (the field-fluid exchange is applied in the EM step); flux on the
    // SD2 interface states, central part Rc and LxF part Rl with the fluid spectral radius (as Hx/Hy_flux_2d_SD2)
    // ORIGINAL (v0.2):
    // auto efl_rhs = [&](doublearray2d& Rc, doublearray2d& Rl) {
    //     doublearray1d uv(L);
    //     auto st = [&](const doublearray3d& U, long a, long b, double& e, double& fx, double& fy, double& rx, double& ry) {
    //         for (long q = 0; q < L; q++) uv(q) = U(a,b,q);
    //         double r = uv(0), vx = uv(1)/r, vy = uv(2)/r, vz = uv(3)/r;
    //         double kin = 0.5*r*(vx*vx + vy*vy + vz*vz);
    //         double pp = (gam_p - 1.0)*(uv(7) - kin - 0.5*(uv(4)*uv(4) + uv(5)*uv(5) + uv(6)*uv(6)));
    //         e = kin + pp/(gam_p - 1.0); fx = (e + pp)*vx; fy = (e + pp)*vy;
    //         spectral_radii(uv, parameters, rx, ry); };
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double el, fxl, fyl, rxl, ryl, er, fxr, fyr, rxr, ryr, Fc[4], Fl[4];
    //             st(u_E, j, k, el, fxl, fyl, rxl, ryl); st(u_W, j+1, k, er, fxr, fyr, rxr, ryr);
    //             Fc[0] = 0.5*(fxl + fxr); Fl[0] = -0.5*std::max(rxl, rxr)*(er - el);
    //             st(u_E, j-1, k, el, fxl, fyl, rxl, ryl); st(u_W, j, k, er, fxr, fyr, rxr, ryr);
    //             Fc[1] = 0.5*(fxl + fxr); Fl[1] = -0.5*std::max(rxl, rxr)*(er - el);
    //             st(u_N, j, k, el, fxl, fyl, rxl, ryl); st(u_S, j, k+1, er, fxr, fyr, rxr, ryr);
    //             Fc[2] = 0.5*(fyl + fyr); Fl[2] = -0.5*std::max(ryl, ryr)*(er - el);
    //             st(u_N, j, k-1, el, fxl, fyl, rxl, ryl); st(u_S, j, k, er, fxr, fyr, rxr, ryr);
    //             Fc[3] = 0.5*(fyl + fyr); Fl[3] = -0.5*std::max(ryl, ryr)*(er - el);
    //             Rc(j,k) = -(Fc[0] - Fc[1])/dx_cell(j) - (Fc[2] - Fc[3])/dy_cell(k);
    //             Rl(j,k) = -(Fl[0] - Fl[1])/dx_cell(j) - (Fl[2] - Fl[3])/dy_cell(k);
    //         }
    // };
    // NEW (2026-12-03): moved unchanged to StepCtxE::efl_rhs (energy_exchange.cc); forwarder
    auto efl_rhs = [&](doublearray2d& Rc, doublearray2d& Rl) { ctxe.efl_rhs(Rc, Rl); };
    // e_f is held through an EM half step (B changes, e_f does not), then the exchange of that half is added
    // ORIGINAL (v0.2):
    // auto keep_ef = [&]() { for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) Ekeep(j,k) = ef_c(j,k); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::keep_ef (energy_exchange.cc); forwarder
    auto keep_ef = [&]() { ctxe.keep_ef(); };
    // ORIGINAL (v0.2):
    // auto restore_ef = [&]() { for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) setEf(j, k, Ekeep(j,k));
    //                           boundary_conditions(un, parameters, id, p); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::restore_ef (energy_exchange.cc); forwarder
    auto restore_ef = [&]() { ctxe.restore_ef(); };
    // ORIGINAL (v0.2):
    // auto efb_apply = [&]() {
    //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eQ)(j,k)); (*eQ)(j,k) = 0.0; }
    //     // NEW (2026-11-20): electron entropy source (gamma-1) n^{1-gamma} Q_e
    //     // NEW (2026-11-24): hyper-resistive energy flux divergence (design 3.1), e_f only
    //     if (pe_on && eta_H > 0.0)
    //         for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eDH)(j,k)); (*eDH)(j,k) = 0.0; }
    //     // NEW (2026-11-29): Hall transport of electron energy, design 9.2 (replaces the enthalpy flux of the fluid step)
    //     if (pe_on)
    //         for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eHf)(j,k)); (*eHf)(j,k) = 0.0; }
    //     if (pe_on)
    //         for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
    //         {
    //             double src = (gam_p - 1.0)*pow(un(j,k,0), 1.0 - gam_p)*(*eQe)(j,k);
    //             un(j,k,8) += src; (*eQe)(j,k) = 0.0;
    //             pe_src_cum += src*dx_cell(j)*dy_cell(k);   // NEW (2026-11-21): rank-local budget for the PE line
    //             if (src < 0.0) pe_src_neg++;
    //         }
    //     boundary_conditions(un, parameters, id, p); };
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_apply (energy_exchange.cc); forwarder
    auto efb_apply = [&]() { ctxe.efb_apply(); };
    // electron-inertia stress -div T_e, T_e = d_e^2 (J J - 1/2 |J|^2 I), compact J (C^T B) averaged to the fluid
    // faces; B is frozen in the fluid step, so one evaluation serves both Heun stages (x dt_fluid)
    // ORIGINAL (v0.2):
    // static doublearray3d *eDm = 0;
    // NEW (2026-12-03): contents in StepState (step_state.h), same names
    doublearray3d *&eDm = step_state.eDm;
    if (efb && eDm == 0) eDm = new doublearray3d(J+4, K+4, 3);
    // ORIGINAL (v0.2):
    // auto efb_stress = [&]() {
    //     efb_snap(*eT, false);
    //     const doublearray3d& B = *eT;
    //     const double ddx = dx_cell(2), ddy = dy_cell(2), d2 = de*de;
    //     auto Jxy = [&](long a, long b) { return  (B(a,b+1,2) - B(a,b,2))/ddy; };                     // Jx on y-face (a,b+1/2)
    //     auto Jyx = [&](long a, long b) { return -(B(a+1,b,2) - B(a,b,2))/ddx; };                     // Jy on x-face (a+1/2,b)
    //     auto Jzn = [&](long a, long b) { return (B(a+1,b,1) - B(a,b,1))/ddx - (B(a,b+1,0) - B(a,b,0))/ddy; };   // node
    //     auto fx = [&](long a, long b, double* f) {   // x-face (a+1/2, b)
    //         double jx = 0.25*(Jxy(a,b) + Jxy(a,b-1) + Jxy(a+1,b) + Jxy(a+1,b-1));
    //         double jy = Jyx(a,b), jz = 0.5*(Jzn(a,b) + Jzn(a,b-1)), j2 = jx*jx + jy*jy + jz*jz;
    //         f[0] = d2*(jx*jx - 0.5*j2); f[1] = d2*jx*jy; f[2] = d2*jx*jz; };
    //     auto fy = [&](long a, long b, double* f) {   // y-face (a, b+1/2)
    //         double jy = 0.25*(Jyx(a,b) + Jyx(a-1,b) + Jyx(a,b+1) + Jyx(a-1,b+1));
    //         double jx = Jxy(a,b), jz = 0.5*(Jzn(a,b) + Jzn(a-1,b)), j2 = jx*jx + jy*jy + jz*jz;
    //         f[0] = d2*jy*jx; f[1] = d2*(jy*jy - 0.5*j2); f[2] = d2*jy*jz; };
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double fe[3], fw_[3], fn[3], fs[3];
    //             fx(j, k, fe); fx(j-1, k, fw_); fy(j, k, fn); fy(j, k-1, fs);
    //             for (l = 0; l < 3; l++)
    //                 (*eDm)(j,k,l) = -dt_fluid*((fe[l] - fw_[l])/ddx + (fn[l] - fs[l])/ddy);
    //         }
    // };
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_stress (energy_exchange.cc); forwarder
    auto efb_stress = [&]() { ctxe.efb_stress(); };

    // NEW (2026-11-29): PE_HALL_TEST=1 (debug entry, docs/pe_design.md 9.1): on the initial state, write per cell the
    // electron energy rate implied by the Hall flux of n s_e, A = n^{gamma-1} R_s/(gamma-1), and what e_f receives,
    // B = R_e + A[J.E_pe], with the solver's own routines (reconstruction_2d_SD2, pe_face_current, pe_fluid_rhs,
    // pe_edge_field, efb_JE on the E_pe part of the edge field), to hall_test_pNNN.txt; then stop. Used by
    // tests/test_pe_hall.sh on problem 7.
    // ORIGINAL (v0.2):
    // if (pe_on && getenv("PE_HALL_TEST"))
    // {
    //     // ORIGINAL (2026-11-29, before design 9.2):
    //     // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
    //     // pe_face_current(un, dx_cell(2), dy_cell(2), walls ? 1 : 0, *PJx, *PJy);
    //     // pe_fluid_rhs(u_N, u_S, u_E, u_W, *PJx, *PJy, gam_p, di, dx_cell(2), dy_cell(2), *Prs, *Pre);
    //     // pe_edge_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
    //     // NEW (2026-11-29): design 9.2. Prs = -div F_s, Pre = phi Rq - A[J^c.E_pe] (pe_hall_stage), so B = Pre + JE with JE
    //     // from efb_JE (independent of pe_hall_stage's own edge booking); A - B must be round-off
    //     pe_hall_stage(un, gam_e, di, alpha, dx_cell(2), dy_cell(2), walls ? 1 : 0, *Epe, *Prs, *Pre);
    //     efb_snap(*eT, false);
    //     doublearray3d Et(J+4,K+4,3);   // edge-field layout of efb_JE: 0 Ez nodes, 1 Ey x-faces, 2 Ex y-faces
    //     for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++)
    //     { Et(j,k,0) = 0.0; Et(j,k,1) = (*Epe)(j,k,1); Et(j,k,2) = (*Epe)(j,k,0); }
    //     if (walls) for (j = 0; j < J+4; j++) Et(j,1,2) = Et(j,K+1,2) = 0.0;
    //     char fn[40]; sprintf(fn, "hall_test_p%03d.txt", id);
    //     FILE* f = fopen(fn, "w");
    //     fprintf(f, "# j_global k A B Re JE (cells, 0-based); Re = e_f Hall rate beside Q (design 9.2)\n");
    //     for (k = 2; k < K+2; k++)
    //         for (j = 2; j < J+2; j++)
    //         {
    //             double A = pow(un(j,k,0), gam_p - 1.0)*(*Prs)(j,k)/(gam_p - 1.0);
    //             double JE = efb_JE(*eT, Et, j, k);
    //             fprintf(f, "%ld %ld %.17e %.17e %.17e %.17e\n", (long) id*J + j - 2, k - 2, A, (*Pre)(j,k) + JE, (*Pre)(j,k), JE);
    //         }
    //     fclose(f);
    //     MPI_Barrier(MPI_COMM_WORLD);
    //     if (id == 0) printf("PE_HALL_TEST: wrote hall_test_p*.txt\n");
    //     MPI_Finalize();
    //     exit(0);
    // }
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
    // ORIGINAL (v0.2):
    // if (efb && efb_log)   // EFB_LOG: per fluid step sums (x dA) of the exchange, its J.E part and R_RK
    // {
    //     double a[3] = {efb_sQ, efb_sJE, efb_sR}, g[3];
    //     MPI_Allreduce(a, g, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    //     // ORIGINAL (v0.2):
    //     // static double t_e = 0.0; t_e += dt_fluid;
    //     // NEW (2026-12-03): contents in StepState (step_state.h), same names
    //     double& t_e = step_state.t_e; t_e += dt_fluid;
    //     if (id == 0) printf("EFB t %.5f Q %+.9e JE %+.9e RRK %+.9e\n", t_e, g[0], g[1], g[2]);
    //     efb_sQ = efb_sJE = efb_sR = 0.0;
    // }
    // NEW (2026-12-03): moved unchanged to StepCtxE::efb_log_line (diagnostics.cc)
    ctxe.efb_log_line();

    // ORIGINAL (v0.2):
    // // NEW (2026-11-20): electron pressure diagnostics per fluid step: min p_i, min p_e (abort if p_i < 0)
    // if (pe_on)
    // {
    //     double mn[2] = {1.0e300, 1.0e300}, g[2];
    //     double sm[3] = {0.0, pe_src_cum, (double) pe_src_neg}, gs[3];   // NEW (2026-11-21): sum n s_e dA, source, negatives
    //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) sm[0] += un(j,k,8)*dx_cell(j)*dy_cell(k);
    //     MPI_Allreduce(sm, gs, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
    //     {
    //         double r = un(j,k,0), pe = un(j,k,8)*pow(r, gam_p - 1.0);
    //         double pt = (gam_p - 1.0)*ef_c(j,k) - (gam_p - 1.0)*0.5*(un(j,k,1)*un(j,k,1) + un(j,k,2)*un(j,k,2) + un(j,k,3)*un(j,k,3))/r;
    //         mn[0] = std::min(mn[0], pt - pe); mn[1] = std::min(mn[1], pe);
    //     }
    //     MPI_Allreduce(mn, g, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    //     // ORIGINAL (v0.2):
    //     // static double t_pe = 0.0; t_pe += dt_fluid;
    //     // NEW (2026-12-03): contents in StepState (step_state.h), same names
    //     double& t_pe = step_state.t_pe; t_pe += dt_fluid;
    //     // ORIGINAL (2026-11-20):
    //     // if (id == 0) printf("PE t %.5f min_pi %.6e min_pe %.6e\n", t_pe, g[0], g[1]);
    //     // NEW (2026-11-21): + S = sum n s_e dA, the cumulative heating source and the count of negative sources
    //     if (id == 0) printf("PE t %.5f min_pi %.6e min_pe %.6e S %.15e src %.15e nneg %.0f\n", t_pe, g[0], g[1], gs[0], gs[1], gs[2]);
    //     // NEW (2026-12-03): cumulative n s_e through the conducting y walls (design 10.1a); budget dS = dsrc + dwall
    //     { double gw = 0.0; MPI_Allreduce(&pe_wall_cum, &gw, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    //       if (id == 0) printf("PEWALL t %.5f wall %.15e\n", t_pe, gw); }
    //     if (g[0] < 0.0)
    //     {
    //         if (id == 0) printf("IHMHD2d: ion pressure p - p_e < 0 (%.3e); stopping\n", g[0]);
    //         MPI_Abort(MPI_COMM_WORLD, 1);
    //     }
    // }
    // NEW (2026-12-03): moved unchanged to StepCtxE::pe_diagnostics (diagnostics.cc)
    ctxe.pe_diagnostics();

    // NEW (2026-11-06): EDRIFT=1 (environment): total energy sum e_f + 1/2 <B, B'> per fluid step (B' = B at d_e = 0);
    // diagnostic only, it changes nothing in the solution
    // ORIGINAL (v0.2):
    // if (getenv("EDRIFT"))
    // {
    //     double ef = 0.0, eb = 0.0, g2[2], l2[2];
    //     const double h1 = dx_cell(2), h2 = dy_cell(2);
    //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
    //     {
    //         ef += ef_c(j,k)*h1*h2;
    //         if (de > 0.0) eb += 0.5*(B1_xf(j,k,0)*(*Bp1)(j,k,0) + B2_yf(j,k,0)*(*Bp2)(j,k,0) + un(j,k,6)*(*Bpz)(j,k,0))*h1*h2;
    //         else          eb += 0.5*(B1_xf(j,k,0)*B1_xf(j,k,0) + B2_yf(j,k,0)*B2_yf(j,k,0) + un(j,k,6)*un(j,k,6))*h1*h2;
    //     }
    //     l2[0] = ef; l2[1] = eb;
    //     MPI_Allreduce(l2, g2, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    //     // ORIGINAL (v0.2):
    //     // static double t_ed = 0.0; t_ed += dt_fluid;
    //     // NEW (2026-12-03): contents in StepState (step_state.h), same names
    //     double& t_ed = step_state.t_ed; t_ed += dt_fluid;
    //     if (id == 0) printf("EDRIFT t %.5f Ef %.12e EB %.12e Etot %.12e\n", t_ed, g2[0], g2[1], g2[0] + g2[1]);
    //     // NEW (2026-12-02): the same total at full precision, with the fluid step number (separate line so parsers of
    //     // the EDRIFT line are unaffected)
    //     // ORIGINAL (v0.2):
    //     // static long n_ed = 0; n_ed++;
    //     // NEW (2026-12-03): contents in StepState (step_state.h), same names
    //     long& n_ed = step_state.n_ed; n_ed++;
    //     // ORIGINAL (2026-12-02):
    //     // if (id == 0) printf("ETOT17 step %ld t %.17e Etot %.17e\n", n_ed, t_ed, g2[0] + g2[1]);
    //     // NEW (2026-12-03): + the same total with compensated (Neumaier) summation per rank, the rank partials gathered
    //     // and summed the same way on rank 0, to separate summation error of the diagnostic from changes of the state
    //     // (long double is double on arm64, so it cannot be used)
    //     auto nadd = [](double& s, double& c, double x) { double t = s + x;
    //                                                      c += (std::fabs(s) >= std::fabs(x)) ? (s - t) + x : (x - t) + s; s = t; };
    //     double cs = 0.0, cc = 0.0;
    //     for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
    //     {
    //         nadd(cs, cc, ef_c(j,k)*h1*h2);
    //         if (de > 0.0) { nadd(cs, cc, 0.5*B1_xf(j,k,0)*(*Bp1)(j,k,0)*h1*h2); nadd(cs, cc, 0.5*B2_yf(j,k,0)*(*Bp2)(j,k,0)*h1*h2);
    //                         nadd(cs, cc, 0.5*un(j,k,6)*(*Bpz)(j,k,0)*h1*h2); }
    //         else          { nadd(cs, cc, 0.5*B1_xf(j,k,0)*B1_xf(j,k,0)*h1*h2); nadd(cs, cc, 0.5*B2_yf(j,k,0)*B2_yf(j,k,0)*h1*h2);
    //                         nadd(cs, cc, 0.5*un(j,k,6)*un(j,k,6)*h1*h2); }
    //     }
    //     int np_ed; MPI_Comm_size(MPI_COMM_WORLD, &np_ed);
    //     std::vector<double> all(2*np_ed); double parts[2] = {cs, cc};
    //     MPI_Gather(parts, 2, MPI_DOUBLE, all.data(), 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    //     double ts = 0.0, tc = 0.0;
    //     if (id == 0) for (int r = 0; r < 2*np_ed; r++) nadd(ts, tc, all[r]);
    //     if (id == 0) printf("ETOT17 step %ld t %.17e Etot %.17e Etot_c %.17e\n", n_ed, t_ed, g2[0] + g2[1], ts + tc);
    // }
    // NEW (2026-12-03): moved unchanged to StepCtxE::edrift (diagnostics.cc)
    ctxe.edrift();
}
