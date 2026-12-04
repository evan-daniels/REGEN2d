// NEW (2026-12-03): diagnostics.cc -- per-step diagnostics: PE_HALL_TEST entry, EFB_LOG line, PE / PEWALL lines, EDRIFT / ETOT17 lines (REGEN2d, docs/regen_layout.md 2)
// Former blocks of evolution_2d_SD2 (v0.2 evolution_inertia.cc), now StepCtxE members; bodies unchanged.

#include "step_state.h"
#include <cstdlib>
#include <cstdio>
#include <vector>

using namespace std;

void CENTPACK::StepCtxE::pe_hall_test()
{
    if (pe_on && getenv("PE_HALL_TEST"))
    {
        // ORIGINAL (2026-11-29, before design 9.2):
        // reconstruction_2d_SD2(un, u_N, u_S, u_E, u_W, dx_cell, dx_interface, dy_cell, dy_interface, alpha);
        // pe_face_current(un, dx_cell(2), dy_cell(2), walls ? 1 : 0, *PJx, *PJy);
        // pe_fluid_rhs(u_N, u_S, u_E, u_W, *PJx, *PJy, gam_p, di, dx_cell(2), dy_cell(2), *Prs, *Pre);
        // pe_edge_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
        // NEW (2026-11-29): design 9.2. Prs = -div F_s, Pre = phi Rq - A[J^c.E_pe] (pe_hall_stage), so B = Pre + JE with JE
        // from efb_JE (independent of pe_hall_stage's own edge booking); A - B must be round-off
        pe_hall_stage(un, gam_e, di, alpha, dx_cell(2), dy_cell(2), walls ? 1 : 0, *Epe, *Prs, *Pre);
        efb_snap(*eT, false);
        doublearray3d Et(J+4,K+4,3);   // edge-field layout of efb_JE: 0 Ez nodes, 1 Ey x-faces, 2 Ex y-faces
        for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++)
        { Et(j,k,0) = 0.0; Et(j,k,1) = (*Epe)(j,k,1); Et(j,k,2) = (*Epe)(j,k,0); }
        if (walls) for (j = 0; j < J+4; j++) Et(j,1,2) = Et(j,K+1,2) = 0.0;
        char fn[40]; sprintf(fn, "hall_test_p%03d.txt", id);
        FILE* f = fopen(fn, "w");
        fprintf(f, "# j_global k A B Re JE (cells, 0-based); Re = e_f Hall rate beside Q (design 9.2)\n");
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double A = pow(un(j,k,0), gam_p - 1.0)*(*Prs)(j,k)/(gam_p - 1.0);
                double JE = efb_JE(*eT, Et, j, k);
                fprintf(f, "%ld %ld %.17e %.17e %.17e %.17e\n", (long) id*J + j - 2, k - 2, A, (*Pre)(j,k) + JE, (*Pre)(j,k), JE);
            }
        fclose(f);
        MPI_Barrier(MPI_COMM_WORLD);
        if (id == 0) printf("PE_HALL_TEST: wrote hall_test_p*.txt\n");
        MPI_Finalize();
        exit(0);
    }
}

void CENTPACK::StepCtxE::efb_log_line()
{
    if (efb && efb_log)   // EFB_LOG: per fluid step sums (x dA) of the exchange, its J.E part and R_RK
    {
        double a[3] = {efb_sQ, efb_sJE, efb_sR}, g[3];
        MPI_Allreduce(a, g, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        // ORIGINAL (v0.2):
        // static double t_e = 0.0; t_e += dt_fluid;
        // NEW (2026-12-03): contents in StepState (step_state.h), same names
        double& t_e = step_state.t_e; t_e += dt_fluid;
        if (id == 0) printf("EFB t %.5f Q %+.9e JE %+.9e RRK %+.9e\n", t_e, g[0], g[1], g[2]);
        efb_sQ = efb_sJE = efb_sR = 0.0;
    }
}

void CENTPACK::StepCtxE::pe_diagnostics()
{
    // NEW (2026-11-20): electron pressure diagnostics per fluid step: min p_i, min p_e (abort if p_i < 0)
    if (pe_on)
    {
        double mn[2] = {1.0e300, 1.0e300}, g[2];
        double sm[3] = {0.0, pe_src_cum, (double) pe_src_neg}, gs[3];   // NEW (2026-11-21): sum n s_e dA, source, negatives
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) sm[0] += un(j,k,8)*dx_cell(j)*dy_cell(k);
        MPI_Allreduce(sm, gs, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        {
            double r = un(j,k,0), pe = un(j,k,8)*pow(r, gam_p - 1.0);
            double pt = (gam_p - 1.0)*ef_c(j,k) - (gam_p - 1.0)*0.5*(un(j,k,1)*un(j,k,1) + un(j,k,2)*un(j,k,2) + un(j,k,3)*un(j,k,3))/r;
            mn[0] = std::min(mn[0], pt - pe); mn[1] = std::min(mn[1], pe);
        }
        MPI_Allreduce(mn, g, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        // ORIGINAL (v0.2):
        // static double t_pe = 0.0; t_pe += dt_fluid;
        // NEW (2026-12-03): contents in StepState (step_state.h), same names
        double& t_pe = step_state.t_pe; t_pe += dt_fluid;
        // ORIGINAL (2026-11-20):
        // if (id == 0) printf("PE t %.5f min_pi %.6e min_pe %.6e\n", t_pe, g[0], g[1]);
        // NEW (2026-11-21): + S = sum n s_e dA, the cumulative heating source and the count of negative sources
        if (id == 0) printf("PE t %.5f min_pi %.6e min_pe %.6e S %.15e src %.15e nneg %.0f\n", t_pe, g[0], g[1], gs[0], gs[1], gs[2]);
        // NEW (2026-12-03): cumulative n s_e through the conducting y walls (design 10.1a); budget dS = dsrc + dwall
        { double gw = 0.0; MPI_Allreduce(&pe_wall_cum, &gw, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
          if (id == 0) printf("PEWALL t %.5f wall %.15e\n", t_pe, gw); }
        if (g[0] < 0.0)
        {
            if (id == 0) printf("REGEN2d: ion pressure p - p_e < 0 (%.3e); stopping\n", g[0]);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }
}

void CENTPACK::StepCtxE::edrift()
{
    if (getenv("EDRIFT"))
    {
        double ef = 0.0, eb = 0.0, g2[2], l2[2];
        const double h1 = dx_cell(2), h2 = dy_cell(2);
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        {
            ef += ef_c(j,k)*h1*h2;
            if (de > 0.0) eb += 0.5*(B1_xf(j,k,0)*(*Bp1)(j,k,0) + B2_yf(j,k,0)*(*Bp2)(j,k,0) + un(j,k,6)*(*Bpz)(j,k,0))*h1*h2;
            else          eb += 0.5*(B1_xf(j,k,0)*B1_xf(j,k,0) + B2_yf(j,k,0)*B2_yf(j,k,0) + un(j,k,6)*un(j,k,6))*h1*h2;
        }
        l2[0] = ef; l2[1] = eb;
        MPI_Allreduce(l2, g2, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        // ORIGINAL (v0.2):
        // static double t_ed = 0.0; t_ed += dt_fluid;
        // NEW (2026-12-03): contents in StepState (step_state.h), same names
        double& t_ed = step_state.t_ed; t_ed += dt_fluid;
        if (id == 0) printf("EDRIFT t %.5f Ef %.12e EB %.12e Etot %.12e\n", t_ed, g2[0], g2[1], g2[0] + g2[1]);
        // NEW (2026-12-02): the same total at full precision, with the fluid step number (separate line so parsers of
        // the EDRIFT line are unaffected)
        // ORIGINAL (v0.2):
        // static long n_ed = 0; n_ed++;
        // NEW (2026-12-03): contents in StepState (step_state.h), same names
        long& n_ed = step_state.n_ed; n_ed++;
        // ORIGINAL (2026-12-02):
        // if (id == 0) printf("ETOT17 step %ld t %.17e Etot %.17e\n", n_ed, t_ed, g2[0] + g2[1]);
        // NEW (2026-12-03): + the same total with compensated (Neumaier) summation per rank, the rank partials gathered
        // and summed the same way on rank 0, to separate summation error of the diagnostic from changes of the state
        // (long double is double on arm64, so it cannot be used)
        auto nadd = [](double& s, double& c, double x) { double t = s + x;
                                                         c += (std::fabs(s) >= std::fabs(x)) ? (s - t) + x : (x - t) + s; s = t; };
        double cs = 0.0, cc = 0.0;
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
        {
            nadd(cs, cc, ef_c(j,k)*h1*h2);
            if (de > 0.0) { nadd(cs, cc, 0.5*B1_xf(j,k,0)*(*Bp1)(j,k,0)*h1*h2); nadd(cs, cc, 0.5*B2_yf(j,k,0)*(*Bp2)(j,k,0)*h1*h2);
                            nadd(cs, cc, 0.5*un(j,k,6)*(*Bpz)(j,k,0)*h1*h2); }
            else          { nadd(cs, cc, 0.5*B1_xf(j,k,0)*B1_xf(j,k,0)*h1*h2); nadd(cs, cc, 0.5*B2_yf(j,k,0)*B2_yf(j,k,0)*h1*h2);
                            nadd(cs, cc, 0.5*un(j,k,6)*un(j,k,6)*h1*h2); }
        }
        int np_ed; MPI_Comm_size(MPI_COMM_WORLD, &np_ed);
        std::vector<double> all(2*np_ed); double parts[2] = {cs, cc};
        MPI_Gather(parts, 2, MPI_DOUBLE, all.data(), 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double ts = 0.0, tc = 0.0;
        if (id == 0) for (int r = 0; r < 2*np_ed; r++) nadd(ts, tc, all[r]);
        if (id == 0) printf("ETOT17 step %ld t %.17e Etot %.17e Etot_c %.17e\n", n_ed, t_ed, g2[0] + g2[1], ts + tc);
    }
}
