// NEW (2026-12-03): em_subcycle.cc -- EM sub-cycle: J, frozen fluid state, EM right-hand side and SSP-RK3 stage, the sub-cycle (REGEN2d, docs/regen_layout.md 2)
// Former lambdas of evolution_2d_SD2 (v0.2 evolution_inertia.cc), now StepCtx members; bodies unchanged.

#include "step_state.h"
#include <cstdlib>
#include <cstdio>

using namespace std;

void CENTPACK::StepCtx::compute_J()
{
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double dx = dx_cell(j), dy = dy_cell(k);
                Jc(j,k,0) =  (un(j,k+1,6) - un(j,k-1,6))/(2.0*dy);
                Jc(j,k,1) = -(un(j+1,k,6) - un(j-1,k,6))/(2.0*dx);
                Jc(j,k,2) =  (un(j+1,k,5) - un(j-1,k,5))/(2.0*dx)
                           - (un(j,k+1,4) - un(j,k-1,4))/(2.0*dy);
            }
        boundary_conditions_ct(Jc, id, p, yw_J);
    }

void CENTPACK::StepCtx::freeze_fluid()
{
        for (k = 1; k < K+3; k++)
            for (j = 1; j < J+3; j++)
            {
                rho_N(j,k) = u_N(j,k,0);  rho_S(j,k) = u_S(j,k,0);
                rho_E(j,k) = u_E(j,k,0);  rho_W(j,k) = u_W(j,k,0);
                for (l = 0; l < 3; l++)
                {
                    v_N(j,k,l) = u_N(j,k,l+1)/u_N(j,k,0);
                    v_S(j,k,l) = u_S(j,k,l+1)/u_S(j,k,0);
                    v_E(j,k,l) = u_E(j,k,l+1)/u_E(j,k,0);
                    v_W(j,k,l) = u_W(j,k,l+1)/u_W(j,k,0);
                }
            }
        // NEW (2026-11-20): E_pe from the cell n, n s_e at the freeze time
        // ORIGINAL (2026-11-20 to 2026-11-29):
        // if (pe_on) pe_edge_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
        // NEW (2026-11-29): E_pe = M^T G is recomputed per EM stage by pe_hall_stage (design 9.2), in efb_substep
    }

void CENTPACK::StepCtx::em_rhs(double w)
{
        compute_J();
        double ohm = 0.0, lor = 0.0, hyp = 0.0;
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double dA = dx_cell(j)*dy_cell(k);
                double jx = Jc(j,k,0), jy = Jc(j,k,1), jz = Jc(j,k,2);
                double bx = un(j,k,4), by = un(j,k,5), bz = un(j,k,6);
                double r  = un(j,k,0);
                ohm += eta*(jx*jx + jy*jy + jz*jz)*dA;
                lor += (un(j,k,1)*(jy*bz - jz*by) + un(j,k,2)*(jz*bx - jx*bz)
                      + un(j,k,3)*(jx*by - jy*bx))/r*dA;
            }
        if (eta_H > 0.0)
            hyp = hyper_em(B1_xf, B2_yf, un, dx_interface, dy_interface, eta_H, E_hyper);
        diss(0) += w*dt_em*ohm;
        diss(1) += w*dt_em*hyp;
        diss(2) += w*dt_em*lor;

        // NEW (2026-10-31): d_e = 0 keeps the original calls unchanged (bit-identical to MHD2d)
        // ORIGINAL (pre-2026-11-20):
        // if (de == 0.0)
        // NEW (2026-11-20): d_e = 0 with electron pressure takes the branch below the original one
        if (de == 0.0 && !pe_on)
        {
        reconstruction_em(un, Jc, B1_xf, B2_yf, B_N, B_S, B_E, B_W,
                          J_N, J_S, J_E, J_W,
                          dx_cell, dx_interface, dy_cell, dy_interface, alpha);
        electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
                       B_N, B_S, B_E, B_W, J_N, J_S, J_E, J_W,
                       E_N, E_S, E_E, E_W, di, eta);
        C_flux_em(rho_N, rho_S, rho_E, rho_W, B_N, B_S, B_E, B_W,
                  E_N, E_S, E_E, E_W, lambda_em, mu_em,
                  dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
                  // ORIGINAL (pre-2026-11-06):
                  // eta_H > 0.0 ? &E_hyper : 0, c_whistler);
                  // NEW (2026-11-06): c_whistler removed (0 = the value of every CentPackL reference and paper run)
                  eta_H > 0.0 ? &E_hyper : 0, 0.0);
        }
        // NEW (2026-11-20): d_e = 0, electron pressure on: the original operations plus E_pe and the edge export
        else if (de == 0.0)
        {
        reconstruction_em(un, Jc, B1_xf, B2_yf, B_N, B_S, B_E, B_W,
                          J_N, J_S, J_E, J_W,
                          dx_cell, dx_interface, dy_cell, dy_interface, alpha);
        electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
                       B_N, B_S, B_E, B_W, J_N, J_S, J_E, J_W,
                       E_N, E_S, E_E, E_W, di, eta);
        C_flux_em(rho_N, rho_S, rho_E, rho_W, B_N, B_S, B_E, B_W,
                  E_N, E_S, E_E, E_W, lambda_em, mu_em,
                  dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
                  eta_H > 0.0 ? &E_hyper : 0, 0.0, 0.0, 0.0, efb_edge, Epe);
        }
        else
        {
            // NEW (2026-10-31): E* = -v x B' + (di/rho) J x B' + eta J (+ E_hyper), J from B.
            // B' interface states from the same reconstruction applied to a copy of un whose
            // cell field (4..6) is B'; J states come from Jc (curl of B) unchanged. The LxF
            // upwinding in C_flux_em then acts on the jumps of the evolved variable B'.
            doublearray3d& up = *un_p;
            for (k = 0; k < K+4; k++)
                for (j = 0; j < J+4; j++)
                    for (l = 0; l < L; l++) up(j,k,l) = un(j,k,l);
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    up(j,k,4) = 0.5*((*Bp1)(j,k,0) + (*Bp1)(j-1,k,0));
                    up(j,k,5) = 0.5*((*Bp2)(j,k,0) + (*Bp2)(j,k-1,0));
                    up(j,k,6) = (*Bpz)(j,k,0);
                }
            boundary_conditions(up, parameters, id, p);
            reconstruction_em(up, Jc, *Bp1, *Bp2, *Bp_N, *Bp_S, *Bp_E, *Bp_W,
                              *Jd_N, *Jd_S, *Jd_E, *Jd_W,
                              dx_cell, dx_interface, dy_cell, dy_interface, alpha);
            electric_field(rho_N, rho_S, rho_E, rho_W, v_N, v_S, v_E, v_W,
                           *Bp_N, *Bp_S, *Bp_E, *Bp_W, *Jd_N, *Jd_S, *Jd_E, *Jd_W,
                           E_N, E_S, E_E, E_W, di, eta);
            C_flux_em(rho_N, rho_S, rho_E, rho_W, *Bp_N, *Bp_S, *Bp_E, *Bp_W,
                      E_N, E_S, E_E, E_W, lambda_em, mu_em,
                      dx_interface, dy_interface, di, Cx_em, Cy_em, Cz_em, walls ? 1 : 0, s_B, s_Bz,
                      // ORIGINAL (pre-2026-11-06):
                      // eta_H > 0.0 ? &E_hyper : 0, c_whistler);
                      // NEW (2026-11-06): capped whistler upwind (c_whistler_inertia); edge E* exported for Formulation B
                      // ORIGINAL (pre-2026-11-20):
                      // eta_H > 0.0 ? &E_hyper : 0, 0.0, c_wi, de, efb_edge);
                      // NEW (2026-11-20): + E_pe (null when electron pressure is off)
                      eta_H > 0.0 ? &E_hyper : 0, 0.0, c_wi, de, efb_edge, pe_on ? Epe : 0);
        }
    }

void CENTPACK::StepCtx::em_stage(double a0, double a1)
{
        // NEW (2026-10-31): d_e > 0 -- the CT stage acts on B', then B = (1 - d_e^2 lap_h)^-1 B'
        // per component (div B' = 0 by CT => div B = 0, design doc section 2.3)
        if (de > 0.0)
        {
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    (*Bp1)(j,k,0) = a0*Bx0(j,k) + a1*((*Bp1)(j,k,0) + Cx_em(j,k));
                    (*Bp2)(j,k,0) = a0*By0(j,k) + a1*((*Bp2)(j,k,0) + Cy_em(j,k));
                    (*Bpz)(j,k,0) = a0*Bz0(j,k) + a1*((*Bpz)(j,k,0) + Cz_em(j,k));
                }
            boundary_conditions_ct(*Bp1, id, p, yw_Bx);
            boundary_conditions_ct(*Bp2, id, p, yw_By);
            boundary_conditions_ct(*Bpz, id, p, yw_Bx);

            helmholtz_solve_walls(*Bp1, 0, B1_xf, 0, hz_x, de, hx, hy, id, p);
            helmholtz_solve_walls(*Bp2, 0, B2_yf, 0, hz_y, de, hx, hy, id, p);
            helmholtz_solve_walls(*Bpz, 0, *Bz_tmp, 0, hz_z, de, hx, hy, id, p);
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                    un(j,k,6) = (*Bz_tmp)(j,k,0);

            boundary_conditions_ct(B1_xf, id, p, yw_Bx);
            boundary_conditions_ct(B2_yf, id, p, yw_By);

            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    un(j,k,4) = 0.5*(B1_xf(j,k,0) + B1_xf(j-1,k,0));
                    un(j,k,5) = 0.5*(B2_yf(j,k,0) + B2_yf(j,k-1,0));
                }

            boundary_conditions(un, parameters, id, p);
            return;
        }

        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                B1_xf(j,k,0) = a0*Bx0(j,k) + a1*(B1_xf(j,k,0) + Cx_em(j,k));
                B2_yf(j,k,0) = a0*By0(j,k) + a1*(B2_yf(j,k,0) + Cy_em(j,k));
                un(j,k,6)    = a0*Bz0(j,k) + a1*(un(j,k,6)    + Cz_em(j,k));
            }

        boundary_conditions_ct(B1_xf, id, p, yw_Bx);
        boundary_conditions_ct(B2_yf, id, p, yw_By);

        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                un(j,k,4) = 0.5*(B1_xf(j,k,0) + B1_xf(j-1,k,0));
                un(j,k,5) = 0.5*(B2_yf(j,k,0) + B2_yf(j,k-1,0));
            }

        boundary_conditions(un, parameters, id, p);
    }

void CENTPACK::StepCtx::em_subcycle(double t_target)
{
        int nsub = 0;
        while (t_em < t_target)
        {
            // --- whistler CFL, per cell, global min ---
            double dtp_em = 1.0e30;
            double rx, ry;
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    for (l = 0; l < L; l++) u_cell(l) = un(j,k,l);
                    spectral_radii_em(u_cell, dx_cell(j), dy_cell(k), di, rx, ry);
                    double rate = rx/dx_cell(j) + ry/dy_cell(k);
                    // NEW (2026-10-31): whistler capped at omega_ce by electron inertia:
                    // omega(k) = di|B| k^2 / (rho (1 + de^2 k^2)) at k^2 = khat^2_max = 4/dx^2 + 4/dy^2
                    if (de > 0.0)
                        rate /= 1.0 + de*de*(4.0/(dx_cell(j)*dx_cell(j)) + 4.0/(dy_cell(k)*dy_cell(k)));
                    // NEW (2026-11-06): + the c_whistler_inertia upwind speed c d_i|B| khat/(rho (1 + d_e^2 khat^2)) / h
                    // per direction, khat = pi/h (d_e > 0 only), at the same cfl_em
                    // ORIGINAL (pre-2026-11-07):
                    // if (de > 0.0 && c_wi > 0.0)
                    // {
                    //     double Bm = sqrt(u_cell(4)*u_cell(4) + u_cell(5)*u_cell(5) + u_cell(6)*u_cell(6)), rr = std::max(u_cell(0), 0.1);
                    //     for (int q = 0; q < 2; q++)
                    //     {
                    //         double h = q ? dy_cell(k) : dx_cell(j);
                    //         double kh = M_PI/h;
                    //         rate += c_wi*di*Bm*kh/(rr*(1.0 + de*de*kh*kh))/h;
                    //     }
                    // }
                    // NEW (2026-11-07): term removed from the EM step (no effect on results at 1/2x, 1x, 2x
                    // for c = 0.5; doubled wall time). The upwind speed stays in C_flux_em.
                    if (rate > 0.0)
                        dtp_em = std::min(dtp_em, cfl_em/rate);
                    // parabolic limit of the explicit 4th-order term (SSP-RK3 real-axis
                    // stability ~2.5; max eigenvalue of lap^2 on the 5-point lattice 64/h^4)
                    if (eta_H > 0.0)
                    {
                        double h = std::min(dx_cell(j), dy_cell(k));
                        // ORIGINAL (pre-2026-11-06):
                        // dtp_em = std::min(dtp_em, 2.5*h*h*h*h/(64.0*eta_H));
                        // NEW (2026-11-06): the eta_H term acts on B', so B relaxes at eta_H lam^2/(1 + d_e^2 lam),
                        // lam_max = 8/h^2; the factor 2.0 keeps |R_RK3| <= 1 together with |omega dt| <= 1
                        if (de > 0.0)
                            dtp_em = std::min(dtp_em, 2.0*(1.0 + 8.0*de*de/(h*h))*h*h*h*h/(64.0*eta_H));
                        else
                            dtp_em = std::min(dtp_em, 2.5*h*h*h*h/(64.0*eta_H));
                    }
                }

            if (std::isnan(dtp_em) || std::isinf(dtp_em))
                MPI_Abort(MPI_COMM_WORLD, 1);

            MPI_Allreduce(&dtp_em, &dt_em, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
            dt_em = std::min(dt_em, t_target - t_em);   // land exactly on target

            for (j = 2; j < J+2; j++) lambda_em(j) = dt_em/dx_cell(j);
            for (k = 2; k < K+2; k++) mu_em(k)     = dt_em/dy_cell(k);

            // --- SSP-RK3 (Shu-Osher): stable for the imaginary whistler eigenvalues
            //     without upwind damping, |omega*dt_em| <= sqrt(3) ---
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    Bx0(j,k) = B1_xf(j,k,0);
                    By0(j,k) = B2_yf(j,k,0);
                    Bz0(j,k) = un(j,k,6);
                }
            // NEW (2026-10-31): with d_e > 0 the RK3 base state is B'
            if (de > 0.0)
                for (k = 2; k < K+2; k++)
                    for (j = 2; j < J+2; j++)
                    {
                        Bx0(j,k) = (*Bp1)(j,k,0);
                        By0(j,k) = (*Bp2)(j,k,0);
                        Bz0(j,k) = (*Bpz)(j,k,0);
                    }

            // (Butcher weights of this scheme, for the dissipation integrals: 1/6, 1/6, 2/3)
            // ORIGINAL (pre-2026-11-06):
            // em_rhs(1.0/6.0);  em_stage(0.0,     1.0);       // u1 = u0 + L(u0)
            // em_rhs(1.0/6.0);  em_stage(0.75,    0.25);      // u2 = 3/4 u0 + 1/4 (u1 + L(u1))
            // em_rhs(2.0/3.0);  em_stage(1.0/3.0, 2.0/3.0);   // u3 = 1/3 u0 + 2/3 (u2 + L(u2))
            // NEW (2026-11-06): d_e > 0 runs the same three stages through efb_substep (energy exchange)
            if (efb) efb_substep();
            else
            {
            em_rhs(1.0/6.0);  em_stage(0.0,     1.0);       // u1 = u0 + L(u0)
            em_rhs(1.0/6.0);  em_stage(0.75,    0.25);      // u2 = 3/4 u0 + 1/4 (u1 + L(u1))
            em_rhs(2.0/3.0);  em_stage(1.0/3.0, 2.0/3.0);   // u3 = 1/3 u0 + 2/3 (u2 + L(u2))
            }

            // NEW (2026-11-29): PE_BAT, the E_pe part of Cz_em over this sub-step (E_pe frozen in the half step, so the
            // three SSP-RK3 stages integrate it exactly as dt_em x rate); wall y-faces carry no Ex, as in C_flux_em
            // ORIGINAL (2026-11-29, before design 9.2; E_pe now changes per stage, so PE_BAT accumulates in efb_substep):
            // if (pe_on && pe_bat_field)
            //     for (k = 2; k < K+2; k++)
            //         for (j = 2; j < J+2; j++)
            //         {
            //             double ex_t = (walls && k == K+1) ? 0.0 : (*Epe)(j,k,0);
            //             double ex_b = (walls && k == 2) ? 0.0 : (*Epe)(j,k-1,0);
            //             (*pe_bat_field)(j,k) += dt_em*(-((*Epe)(j,k,1) - (*Epe)(j-1,k,1))/dx_cell(j) + (ex_t - ex_b)/dy_cell(k));
            //         }
            nsub++;
            t_em += dt_em;
        }
        
        if (id == 0) printf("  EM sub-steps: %d\n", nsub);

    }
