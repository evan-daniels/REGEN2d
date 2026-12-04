// NEW (2026-12-03): hyper_resistivity.cc -- hyper-resistive term of Ohm's law, E_H = -eta_H lap J (parameters(6)),
// and its energy flux for the electron-pressure budget. Both routines moved unchanged (REGEN2d, docs/regen_layout.md):
//   hyper_em            from src/em/ct_flux.cc (was C_flux_em.cc)
//   pe_hyper_flux_div   from src/ohm/electron_pressure.cc (calls pe_heat_cell, which stays there)

#include "centpack_2d_SD2.h"
#include <cmath>

using namespace std;

////////////////////////////////////////////////////////////////////////////////
//
// hyper_em -- hyperresistive electric field  E_H = -eta_H lap(J)  on the CT lattice
//
//   Jz at corners (j+1/2, k+1/2) = d(By_face)/dx - d(Bx_face)/dy   -> E_hyper(j,k,2)
//   Jy at x-faces (j+1/2, k)     = -d(Bz)/dx                         -> E_hyper(j,k,1)
//   Jx at y-faces (j, k+1/2)     =  d(Bz)/dy                         -> E_hyper(j,k,0)
//
// Each J is differenced from the ghost-filled B, so its wall values follow the
// existing B wall ghosts: Jz = 0 at the wall corners (By = 0 on the wall faces,
// Bx even), Jx = 0 on the wall faces (Bz even), Jy even across the wall -- the
// same parity as the cell-centred Jc (boundary_conditions_ct mode 3). x is periodic
// through the B ghosts. lap is the compact 5-point stencil on the same lattice
// (uniform mesh assumed, as in mesh.cc).
//
// Returns the rank-local dissipation  eta_H * sum J.(-lap J) dA  over owned points,
// which by summation by parts equals eta_H * sum |grad_h J|^2 dA >= 0.
//
////////////////////////////////////////////////////////////////////////////////

double CENTPACK::hyper_em(const doublearray3d& B1_xf, const doublearray3d& B2_yf,
    const doublearray3d& un, const doublearray1d& dx_interface,
    const doublearray1d& dy_interface, const double& eta_H, doublearray3d& E_hyper)
{
    long j, k, J, K;
    J = un.getIndex1Size() - 4;
    K = un.getIndex2Size() - 4;

    const double dx = dx_interface(2), dy = dy_interface(2);
    const double idx2 = 1.0/(dx*dx), idy2 = 1.0/(dy*dy);

    doublearray2d Jz_c(J+4,K+4), Jy_xf(J+4,K+4), Jx_yf(J+4,K+4);

    for (k = 0; k < K+3; k++)
        for (j = 0; j < J+3; j++)
            Jz_c(j,k) = (B2_yf(j+1,k,0) - B2_yf(j,k,0))/dx - (B1_xf(j,k+1,0) - B1_xf(j,k,0))/dy;
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+3; j++)
            Jy_xf(j,k) = -(un(j+1,k,6) - un(j,k,6))/dx;
    for (k = 0; k < K+3; k++)
        for (j = 0; j < J+4; j++)
            Jx_yf(j,k) = (un(j,k+1,6) - un(j,k,6))/dy;

    auto lap = [&](const doublearray2d& f, long jj, long kk)
    {
        return (f(jj+1,kk) - 2.0*f(jj,kk) + f(jj-1,kk))*idx2
             + (f(jj,kk+1) - 2.0*f(jj,kk) + f(jj,kk-1))*idy2;
    };

    for (k = 1; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            E_hyper(j,k,2) = -eta_H*lap(Jz_c, j, k);
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+2; j++)
            E_hyper(j,k,1) = -eta_H*lap(Jy_xf, j, k);
    for (k = 1; k < K+2; k++)
        for (j = 1; j < J+3; j++)
            E_hyper(j,k,0) = -eta_H*lap(Jx_yf, j, k);

    // owned points: corners / faces (j, k), j, k = 2..J+1, 2..K+1
    // (the bottom wall corner/face k = 1 carries J = 0 and is left out)
    double d = 0.0;
    for (k = 2; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            d += Jz_c(j,k)*E_hyper(j,k,2) + Jy_xf(j,k)*E_hyper(j,k,1) + Jx_yf(j,k)*E_hyper(j,k,0);
    return d*dx*dy;
}

// NEW (2026-11-24): hyper-resistive energy flux for e_f (design 3.1). D = -div F, F = -eta_H grad P,
// P = 1/2 A[|J^c|^2] per cell (as the eta part of pe_heat_cell), on cells 2..J+1, 2..K+1; wall y-faces zero.
void CENTPACK::pe_hyper_flux_div(const doublearray3d& B, const double& eta_H, const double& dx, const double& dy,
    const int& ywall, doublearray2d& D)
{
    long J = B.getIndex1Size() - 4;
    long K = B.getIndex2Size() - 4;
    long j, k;
    doublearray2d P(J+4,K+4), F(J+4,K+4), G(J+4,K+4);
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+3; j++)
            P(j,k) = 0.5*pe_heat_cell(B, 1.0, 0.0, dx, dy, j, k);
    for (k = 2; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            F(j,k) = -eta_H*(P(j+1,k) - P(j,k))/dx;
    for (k = 1; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            G(j,k) = -eta_H*(P(j,k+1) - P(j,k))/dy;
    if (ywall == 1)
        for (j = 2; j < J+2; j++)
            G(j,1) = G(j,K+1) = 0.0;
    for (k = 2; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            D(j,k) = -(F(j,k) - F(j-1,k))/dx - (G(j,k) - G(j,k-1))/dy;
}
