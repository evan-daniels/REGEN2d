// NEW (2026-12-03): energy_exchange.cc -- Formulation B energy exchange: lattice helpers, the EM sub-step booking, e_f keep/restore/apply, e_f rate, inertia stress (REGEN2d, docs/regen_layout.md 2)
// Former lambdas of evolution_2d_SD2 (v0.2 evolution_inertia.cc), now StepCtx members; bodies unchanged.

#include "step_state.h"
#include <cstdlib>
#include <cstdio>

using namespace std;

void CENTPACK::StepCtx::efb_ct3(doublearray3d& T)
{
        for (int c = 0; c < 3; c++)
        {
            for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) (*eZ)(j,k,0) = T(j,k,c);
            boundary_conditions_ct(*eZ, id, p, efb_yw[c]);
            for (k = 0; k < K+4; k++) for (j = 0; j < J+4; j++) T(j,k,c) = (*eZ)(j,k,0);
        }
    }

void CENTPACK::StepCtx::efb_snap(doublearray3d& T, bool prime)
{
        bool pr = prime && de > 0.0;
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                T(j,k,0) = pr ? (*Bp1)(j,k,0) : B1_xf(j,k,0);
                T(j,k,1) = pr ? (*Bp2)(j,k,0) : B2_yf(j,k,0);
                T(j,k,2) = pr ? (*Bpz)(j,k,0) : un(j,k,6);
            }
        efb_ct3(T);
    }

double CENTPACK::StepCtx::efb_w(const doublearray3d& B, const doublearray3d& P, long a, long b)
{
        return 0.25*(B(a-1,b,0)*P(a-1,b,0) + B(a,b,0)*P(a,b,0))
             + 0.25*(B(a,b-1,1)*P(a,b-1,1) + B(a,b,1)*P(a,b,1)) + 0.5*B(a,b,2)*P(a,b,2); }

double CENTPACK::StepCtx::efb_divS(const doublearray3d& B, const doublearray3d& E, long a, long b)
{
        const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
        auto F1y = [&](long jj, long kk) { return  E(jj,kk,0)*0.5*(B(jj,kk,0) + B(jj,kk+1,0)); };
        auto F2x = [&](long jj, long kk) { return -E(jj,kk,0)*0.5*(B(jj,kk,1) + B(jj+1,kk,1)); };
        auto F3x = [&](long jj, long kk) { return  E(jj,kk,1)*0.5*(B(jj,kk,2) + B(jj+1,kk,2)); };
        auto F3y = [&](long jj, long kk) { return -E(jj,kk,2)*0.5*(B(jj,kk,2) + B(jj,kk+1,2)); };
        auto dX  = [&](long jj, long kk) { return (F1y(jj,kk) - F1y(jj,kk-1))/ddy; };
        auto dY  = [&](long jj, long kk) { return (F2x(jj,kk) - F2x(jj-1,kk))/ddx; };
        return 0.5*(dX(a-1,b) + dX(a,b)) + 0.5*(dY(a,b-1) + dY(a,b))
             + (F3x(a,b) - F3x(a-1,b))/ddx + (F3y(a,b) - F3y(a,b-1))/ddy; }

double CENTPACK::StepCtx::efb_JE(const doublearray3d& B, const doublearray3d& E, long a, long b)
{
        const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
        auto qa = [&](long jj, long kk) { return -(B(jj,kk+1,0) - B(jj,kk,0))/ddy*E(jj,kk,0); };
        auto qb = [&](long jj, long kk) { return  (B(jj+1,kk,1) - B(jj,kk,1))/ddx*E(jj,kk,0); };
        auto qc = [&](long jj, long kk) { return -(B(jj+1,kk,2) - B(jj,kk,2))/ddx*E(jj,kk,1); };
        auto qd = [&](long jj, long kk) { return  (B(jj,kk+1,2) - B(jj,kk,2))/ddy*E(jj,kk,2); };
        auto jX = [&](long jj, long kk) { return 0.5*(qa(jj,kk) + qa(jj,kk-1)); };
        auto jY = [&](long jj, long kk) { return 0.5*(qb(jj,kk) + qb(jj-1,kk)); };
        return 0.5*(jX(a-1,b) + jX(a,b)) + 0.5*(jY(a,b-1) + jY(a,b))
             + 0.5*(qc(a,b) + qc(a-1,b)) + 0.5*(qd(a,b) + qd(a,b-1)); }

double CENTPACK::StepCtx::efb_divG(const doublearray3d& Fd, const doublearray3d& G, long a, long b)
{
        const double ddx = hx > 0.0 ? hx : dx_cell(2), ddy = hy > 0.0 ? hy : dy_cell(2);
        auto gx = [&](int c, long jj, long kk) { return (Fd(jj,kk,c)*G(jj+1,kk,c) - G(jj,kk,c)*Fd(jj+1,kk,c))/ddx; };
        auto gy = [&](int c, long jj, long kk) { return (Fd(jj,kk,c)*G(jj,kk+1,c) - G(jj,kk,c)*Fd(jj,kk+1,c))/ddy; };
        auto dl = [&](int c, long jj, long kk) { return (gx(c,jj,kk) - gx(c,jj-1,kk))/ddx + (gy(c,jj,kk) - gy(c,jj,kk-1))/ddy; };
        return 0.5*(dl(0,a-1,b) + dl(0,a,b)) + 0.5*(dl(1,a,b-1) + dl(1,a,b)) + dl(2,a,b); }

double CENTPACK::StepCtx::efb_wd(const doublearray3d& Bd, const doublearray3d& P, const doublearray3d& B, const doublearray3d& Cd, long a, long b)
{
        auto v = [&](int c, long jj, long kk) { return 0.5*(Bd(jj,kk,c)*P(jj,kk,c) + B(jj,kk,c)*Cd(jj,kk,c)); };
        return 0.5*(v(0,a-1,b) + v(0,a,b)) + 0.5*(v(1,a,b-1) + v(1,a,b)) + v(2,a,b); }

void CENTPACK::StepCtx::efb_substep()
{
        const double A0[3] = {0.0, 0.75, 1.0/3.0}, A1[3] = {1.0, 0.25, 2.0/3.0}, BW[3] = {1.0/6.0, 1.0/6.0, 2.0/3.0};
        doublearray3d& Pn = *eBps;
        efb_snap(*eB0, false);
        efb_snap(Pn, true);
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            { (*eW0)(j,k) = efb_w(*eB0, Pn, j, k); (*eDiv)(j,k) = 0.0; (*eJE)(j,k) = 0.0; (*eWd)(j,k) = 0.0; }
        // NEW (2026-11-29): design 9.2, n s_e base state of the sub-step
        if (pe_on) for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) (*eHq0)(j,k) = un(j,k,8);
        for (int s = 0; s < 3; s++)
        {
            efb_snap(*eBs, false);
            if (efb_log) efb_snap(Pn, true);
            // NEW (2026-11-29): design 9.2, E_pe = M^T G and the Hall rates from the stage Bz and n s_e (n frozen)
            if (pe_on) pe_hall_stage(un, gam_e, di, alpha, dx_cell(2), dy_cell(2), walls ? 1 : 0, *Epe, *Prs, *Pre);
            // NEW (2026-12-01): PE_NOBAT twin runs, the field sees only the gradient part of E_pe (no battery)
            if (pe_on && pe_nobat) pe_grad_field(un, gam_e, di, dx_cell(2), dy_cell(2), *Epe);
            efb_edge = eE;
            em_rhs(BW[s]);
            efb_edge = 0;
            // NEW (2026-11-29): design 9.2, n s_e takes the same Shu-Osher stage as B (so the sub-step change is
            // dt_em sum_s b_s Rq_s), e_f accumulates dt_em b_s (phi Rq - A[J^c.E_pe]); PE_BAT per stage likewise.
            // em_stage below fills the ghosts of n s_e (boundary_conditions on un).
            if (pe_on)
            {
                for (k = 2; k < K+2; k++)
                    for (j = 2; j < J+2; j++)
                    {
                        (*eHf)(j,k) += BW[s]*dt_em*(*Pre)(j,k);
                        un(j,k,8) = A0[s]*(*eHq0)(j,k) + A1[s]*(un(j,k,8) + dt_em*(*Prs)(j,k));
                        pe_wall_cum += BW[s]*dt_em*(*Prs)(j,k)*dx_cell(j)*dy_cell(k);   // NEW (2026-12-03)
                    }
                if (pe_bat_field)
                    for (k = 2; k < K+2; k++)
                        for (j = 2; j < J+2; j++)
                        {
                            // ORIGINAL (2026-11-29):
                            // double ex_t = (walls && k == K+1) ? 0.0 : (*Epe)(j,k,0);
                            // double ex_b = (walls && k == 2) ? 0.0 : (*Epe)(j,k-1,0);
                            // NEW (2026-12-01): design 10.1, the wall edges carry the gradient part of E_pe
                            double ex_t = (*Epe)(j,k,0);
                            double ex_b = (*Epe)(j,k-1,0);
                            (*pe_bat_field)(j,k) += BW[s]*dt_em*(-((*Epe)(j,k,1) - (*Epe)(j-1,k,1))/dx_cell(j) + (ex_t - ex_b)/dy_cell(k));
                        }
            }
            if (efb_log)
            {
                for (k = 2; k < K+2; k++)
                    for (j = 2; j < J+2; j++)
                    { (*eCd)(j,k,0) = Cx_em(j,k)/dt_em; (*eCd)(j,k,1) = Cy_em(j,k)/dt_em; (*eCd)(j,k,2) = Cz_em(j,k)/dt_em; }
                efb_ct3(*eCd);
            }
            em_stage(A0[s], A1[s]);
            efb_snap(*eT, false);
            for (k = 0; k < K+4; k++)
                for (j = 0; j < J+4; j++)
                    for (l = 0; l < 3; l++)
                        (*eBd)(j,k,l) = ((*eT)(j,k,l) - A0[s]*(*eB0)(j,k,l) - A1[s]*(*eBs)(j,k,l))/(A1[s]*dt_em);
            for (k = 2; k < K+2; k++)
                for (j = 2; j < J+2; j++)
                {
                    double d = efb_divS(*eBs, *eE, j, k);
                    if (de > 0.0) d += 0.5*de*de*efb_divG(*eBd, *eBs, j, k);
                    (*eDiv)(j,k) += BW[s]*d;
                    // NEW (2026-11-20): electron heating (eta, eta_H) from the stage field, design 3
                    if (pe_on)
                        // ORIGINAL (pre-2026-11-29):
                        // (*eQe)(j,k) += BW[s]*dt_em*f_e*pe_heat_cell(*eBs, eta, eta_H, dx_cell(2), dy_cell(2), j, k);
                        // NEW (2026-11-29): Ohmic all to electrons, hyper-resistive share f_eH. At f_eH = 1 the original
                        // single call (one fused rounding of the eta_H term; the split sum differs in the last bit)
                        if (f_eH == 1.0)
                            (*eQe)(j,k) += BW[s]*dt_em*pe_heat_cell(*eBs, eta, eta_H, dx_cell(2), dy_cell(2), j, k);
                        else
                            (*eQe)(j,k) += BW[s]*dt_em*(pe_heat_cell(*eBs, eta, 0.0, dx_cell(2), dy_cell(2), j, k)
                                                        + f_eH*pe_heat_cell(*eBs, 0.0, eta_H, dx_cell(2), dy_cell(2), j, k));
                    if (efb_log)
                    {
                        (*eJE)(j,k) += BW[s]*efb_JE(*eBs, *eE, j, k);
                        (*eWd)(j,k) += BW[s]*efb_wd(*eBd, Pn, *eBs, *eCd, j, k);
                    }
                }
            // NEW (2026-12-01): design 10.1 option (b). The gradient-part Ex on the wall edges would carry the Poynting
            // flux -Ex Bz out through the wall; the conductor's potential carries it back, so it is booked into the
            // wall-row e_f instead: e_f += dt_em b_s (wall part of efb_divS). eDiv keeps it, so the per-cell EFB check
            // is unchanged; the total (field + e_f) has no wall flux.
            if (pe_on && walls)
            {
                const double ddy = hy > 0.0 ? hy : dy_cell(2);
                for (j = 2; j < J+2; j++)
                {
                    (*eHf)(j,2)   += BW[s]*dt_em*( (*eE)(j,1,2)*0.5*((*eBs)(j,1,2) + (*eBs)(j,2,2))/ddy);
                    (*eHf)(j,K+1) += BW[s]*dt_em*(-(*eE)(j,K+1,2)*0.5*((*eBs)(j,K+1,2) + (*eBs)(j,K+2,2))/ddy);
                }
            }
            // NEW (2026-11-24): hyper-resistive energy flux, e_f += dt_em b_s D (design 3.1)
            if (pe_on && eta_H > 0.0)
            {
                pe_hyper_flux_div(*eBs, eta_H, dx_cell(2), dy_cell(2), walls ? 1 : 0, *eDs);
                for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) (*eDH)(j,k) += BW[s]*dt_em*(*eDs)(j,k);
            }
        }
        // end of sub-step: exchange to e_f, per cell
        efb_snap(*eT, false);
        efb_snap(Pn, true);
        double rmax = 0.0, qmax = 0.0, rrmax = 0.0, sE = 0.0, sEa = 0.0, sQ = 0.0, sJE = 0.0, sR = 0.0;
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double dA = dx_cell(j)*dy_cell(k);
                double dw = efb_w(*eT, Pn, j, k) - (*eW0)(j,k);
                double dE = -dt_em*(*eDiv)(j,k);
                double Q  = dE - dw;
                (*eQ)(j,k) += Q;
                sE += dE*dA; sEa += fabs(dE)*dA; sQ += Q*dA;
                if (efb_log)
                {
                    double R = -(dw - dt_em*(*eWd)(j,k));
                    double res = Q - (dt_em*(*eJE)(j,k) + R);
                    rmax = std::max(rmax, fabs(res)); qmax = std::max(qmax, fabs(Q)); rrmax = std::max(rrmax, fabs(R));
                    sJE += dt_em*(*eJE)(j,k)*dA; sR += R*dA;
                }
            }
        efb_sQ += sQ; efb_sJE += sJE; efb_sR += sR;
        if (efb_nsub < efb_check)
        {
            double a[3] = {rmax, qmax, rrmax}, ga[3], b[5] = {sE, sEa, sQ, sJE, sR}, gb[5];
            MPI_Allreduce(a, ga, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(b, gb, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            if (id == 0)
                printf("EFBCHK sub %ld dt_em %.3e  cell: max|Q - dt bJE - R_RK|/max|Q| %.2e  max|R_RK|/max|Q| %.2e  "
                       "global: sum dE/sum|dE| %.2e  sum Q %+.6e  sum dt bJE %+.6e  sum R_RK %+.6e\n",
                       efb_nsub, dt_em, ga[0]/ga[1], ga[2]/ga[1], gb[0]/gb[1], gb[2], gb[3], gb[4]);
        }
        efb_nsub++;
    }

double CENTPACK::StepCtxE::ef_c(long a, long b)
{ return un(a,b,7) - 0.5*(un(a,b,4)*un(a,b,4) + un(a,b,5)*un(a,b,5) + un(a,b,6)*un(a,b,6)); }

void CENTPACK::StepCtxE::setEf(long a, long b, double e)
{ un(a,b,7) = e + 0.5*(un(a,b,4)*un(a,b,4) + un(a,b,5)*un(a,b,5) + un(a,b,6)*un(a,b,6)); }

void CENTPACK::StepCtxE::efl_rhs(doublearray2d& Rc, doublearray2d& Rl)
{
        doublearray1d uv(L);
        auto st = [&](const doublearray3d& U, long a, long b, double& e, double& fx, double& fy, double& rx, double& ry) {
            for (long q = 0; q < L; q++) uv(q) = U(a,b,q);
            double r = uv(0), vx = uv(1)/r, vy = uv(2)/r, vz = uv(3)/r;
            double kin = 0.5*r*(vx*vx + vy*vy + vz*vz);
            double pp = (gam_p - 1.0)*(uv(7) - kin - 0.5*(uv(4)*uv(4) + uv(5)*uv(5) + uv(6)*uv(6)));
            e = kin + pp/(gam_p - 1.0); fx = (e + pp)*vx; fy = (e + pp)*vy;
            spectral_radii(uv, parameters, rx, ry); };
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double el, fxl, fyl, rxl, ryl, er, fxr, fyr, rxr, ryr, Fc[4], Fl[4];
                st(u_E, j, k, el, fxl, fyl, rxl, ryl); st(u_W, j+1, k, er, fxr, fyr, rxr, ryr);
                Fc[0] = 0.5*(fxl + fxr); Fl[0] = -0.5*std::max(rxl, rxr)*(er - el);
                st(u_E, j-1, k, el, fxl, fyl, rxl, ryl); st(u_W, j, k, er, fxr, fyr, rxr, ryr);
                Fc[1] = 0.5*(fxl + fxr); Fl[1] = -0.5*std::max(rxl, rxr)*(er - el);
                st(u_N, j, k, el, fxl, fyl, rxl, ryl); st(u_S, j, k+1, er, fxr, fyr, rxr, ryr);
                Fc[2] = 0.5*(fyl + fyr); Fl[2] = -0.5*std::max(ryl, ryr)*(er - el);
                st(u_N, j, k-1, el, fxl, fyl, rxl, ryl); st(u_S, j, k, er, fxr, fyr, rxr, ryr);
                Fc[3] = 0.5*(fyl + fyr); Fl[3] = -0.5*std::max(ryl, ryr)*(er - el);
                Rc(j,k) = -(Fc[0] - Fc[1])/dx_cell(j) - (Fc[2] - Fc[3])/dy_cell(k);
                Rl(j,k) = -(Fl[0] - Fl[1])/dx_cell(j) - (Fl[2] - Fl[3])/dy_cell(k);
            }
    }

void CENTPACK::StepCtxE::keep_ef()
{ for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) Ekeep(j,k) = ef_c(j,k); }

void CENTPACK::StepCtxE::restore_ef()
{ for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) setEf(j, k, Ekeep(j,k));
                              boundary_conditions(un, parameters, id, p); }

void CENTPACK::StepCtxE::efb_apply()
{
        for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eQ)(j,k)); (*eQ)(j,k) = 0.0; }
        // NEW (2026-11-20): electron entropy source (gamma-1) n^{1-gamma} Q_e
        // NEW (2026-11-24): hyper-resistive energy flux divergence (design 3.1), e_f only
        if (pe_on && eta_H > 0.0)
            for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eDH)(j,k)); (*eDH)(j,k) = 0.0; }
        // NEW (2026-11-29): Hall transport of electron energy, design 9.2 (replaces the enthalpy flux of the fluid step)
        if (pe_on)
            for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++) { setEf(j, k, ef_c(j,k) + (*eHf)(j,k)); (*eHf)(j,k) = 0.0; }
        if (pe_on)
            for (k = 2; k < K+2; k++) for (j = 2; j < J+2; j++)
            {
                double src = (gam_p - 1.0)*pow(un(j,k,0), 1.0 - gam_p)*(*eQe)(j,k);
                un(j,k,8) += src; (*eQe)(j,k) = 0.0;
                pe_src_cum += src*dx_cell(j)*dy_cell(k);   // NEW (2026-11-21): rank-local budget for the PE line
                if (src < 0.0) pe_src_neg++;
            }
        boundary_conditions(un, parameters, id, p); }

void CENTPACK::StepCtxE::efb_stress()
{
        efb_snap(*eT, false);
        const doublearray3d& B = *eT;
        const double ddx = dx_cell(2), ddy = dy_cell(2), d2 = de*de;
        auto Jxy = [&](long a, long b) { return  (B(a,b+1,2) - B(a,b,2))/ddy; };                     // Jx on y-face (a,b+1/2)
        auto Jyx = [&](long a, long b) { return -(B(a+1,b,2) - B(a,b,2))/ddx; };                     // Jy on x-face (a+1/2,b)
        auto Jzn = [&](long a, long b) { return (B(a+1,b,1) - B(a,b,1))/ddx - (B(a,b+1,0) - B(a,b,0))/ddy; };   // node
        auto fx = [&](long a, long b, double* f) {   // x-face (a+1/2, b)
            double jx = 0.25*(Jxy(a,b) + Jxy(a,b-1) + Jxy(a+1,b) + Jxy(a+1,b-1));
            double jy = Jyx(a,b), jz = 0.5*(Jzn(a,b) + Jzn(a,b-1)), j2 = jx*jx + jy*jy + jz*jz;
            f[0] = d2*(jx*jx - 0.5*j2); f[1] = d2*jx*jy; f[2] = d2*jx*jz; };
        auto fy = [&](long a, long b, double* f) {   // y-face (a, b+1/2)
            double jy = 0.25*(Jyx(a,b) + Jyx(a-1,b) + Jyx(a,b+1) + Jyx(a-1,b+1));
            double jx = Jxy(a,b), jz = 0.5*(Jzn(a,b) + Jzn(a-1,b)), j2 = jx*jx + jy*jy + jz*jz;
            f[0] = d2*jy*jx; f[1] = d2*(jy*jy - 0.5*j2); f[2] = d2*jy*jz; };
        for (k = 2; k < K+2; k++)
            for (j = 2; j < J+2; j++)
            {
                double fe[3], fw_[3], fn[3], fs[3];
                fx(j, k, fe); fx(j-1, k, fw_); fy(j, k, fn); fy(j, k-1, fs);
                for (l = 0; l < 3; l++)
                    (*eDm)(j,k,l) = -dt_fluid*((fe[l] - fw_[l])/ddx + (fn[l] - fs[l])/ddy);
            }
    }
