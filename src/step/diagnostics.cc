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
