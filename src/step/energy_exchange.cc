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
