////////////////////////////////////////////////////////////////////////////////
//
// NEW (2026-11-20): electron_pressure.cc -- electron pressure (Biermann battery), docs/pe_design.md
//
// Electron state: un(:,:,8) = n s_e, s_e = p_e/n^gamma (L = 9, parameters(10) = Te_Ti > 0).
// Slot 7 keeps the total energy with p = p_i + p_e; p_i = p - p_e is derived.
//
//   pe_edge_field   E_pe = -d_i grad p_e / n = -d_i (grad h - T grad s) on the CT edges (design 2.2):
//                   E_pe(j,k,0) = Ex on y-face (j, k+1/2), E_pe(j,k,1) = Ey on x-face (j+1/2, k), (j,k,2) = 0.
//                   The h part is a node gradient, so its discrete curl vanishes; the battery comes from
//                   T grad s only and is zero for uniform s_e.
//   pe_face_current in-plane J on the fluid faces from the node average of cell Bz (divergence-free per cell):
//                   Jx_xf(j,k) at (j+1/2, k), Jy_yf(j,k) at (j, k+1/2); Jy = 0 on the wall faces.
//   pe_fluid_rhs    Hall part of the n s_e flux, -d_i s_e J_n (upwind on the reconstructed s_e), and the electron
//                   enthalpy flux -d_i H_e J_n/n (NEW 2026-11-29; was -d_i H_e J_n) added to the e_f equation (design 4.1, 4.2); rates per cell.
//   pe_heat_cell    eta A[|J^c|^2] + eta_H A[|grad_h J^c|^2] per cell from the compact J of a 3-component CT
//                   snapshot B (0 Bx x-faces, 1 By y-faces, 2 Bz cells), uniform mesh (design 3).
//
////////////////////////////////////////////////////////////////////////////////

#include "centpack_2d_SD2.h"
#include <cmath>

using namespace std;

// NEW (2026-11-29): PE_BAT=1 diagnostic, accumulated battery source -int curl(E_pe) dt per cell (Bz, or B'z when d_e > 0);
// allocated in evolution_inertia, written to bat_files/ by writeout. Null = off.
doublearray2d* pe_bat_field = 0;

void CENTPACK::pe_edge_field(const doublearray3d& un, const double& gamma, const double& di,
    const double& dx, const double& dy, doublearray3d& E_pe)
{
    long J = un.getIndex1Size() - 4;
    long K = un.getIndex2Size() - 4;
    long j, k;
    const double g1 = gamma - 1.0;

    doublearray2d T(J+4,K+4), hN(J+4,K+4), lN(J+4,K+4), hc(J+4,K+4), lc(J+4,K+4);
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
        {
            double n = un(j,k,0), s = un(j,k,8)/n;
            T(j,k)  = s*pow(n, g1);
            hc(j,k) = gamma*T(j,k)/g1;
            lc(j,k) = log(s);
        }
    // node (j+1/2, k+1/2) stored at (j, k)
    for (k = 0; k < K+3; k++)
        for (j = 0; j < J+3; j++)
        {
            hN(j,k) = 0.25*(hc(j,k) + hc(j+1,k) + hc(j,k+1) + hc(j+1,k+1));
            lN(j,k) = 0.25*(lc(j,k) + lc(j+1,k) + lc(j,k+1) + lc(j+1,k+1));
        }
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
            E_pe(j,k,0) = E_pe(j,k,1) = E_pe(j,k,2) = 0.0;
    // Ey on x-faces (j+1/2, k): same ranges as E_hyper(.,.,1) in C_flux_em
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+2; j++)
        {
            double Tf = 0.5*(T(j,k) + T(j+1,k));
            E_pe(j,k,1) = -di*((hN(j,k) - hN(j,k-1))/dy - Tf*(lN(j,k) - lN(j,k-1))/(g1*dy));
        }
    // Ex on y-faces (j, k+1/2): same ranges as E_hyper(.,.,0)
    for (k = 1; k < K+2; k++)
        for (j = 1; j < J+3; j++)
        {
            double Tf = 0.5*(T(j,k) + T(j,k+1));
            E_pe(j,k,0) = -di*((hN(j,k) - hN(j-1,k))/dx - Tf*(lN(j,k) - lN(j-1,k))/(g1*dx));
        }
}

void CENTPACK::pe_face_current(const doublearray3d& un, const double& dx, const double& dy, const int& ywall,
    doublearray2d& Jx_xf, doublearray2d& Jy_yf)
{
    long J = un.getIndex1Size() - 4;
    long K = un.getIndex2Size() - 4;
    long j, k;
    doublearray2d BzN(J+4,K+4);
    for (k = 0; k < K+3; k++)
        for (j = 0; j < J+3; j++)
            BzN(j,k) = 0.25*(un(j,k,6) + un(j+1,k,6) + un(j,k+1,6) + un(j+1,k+1,6));
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
            Jx_xf(j,k) = Jy_yf(j,k) = 0.0;
    for (k = 1; k < K+3; k++)
        for (j = 0; j < J+3; j++)
            Jx_xf(j,k) = (BzN(j,k) - BzN(j,k-1))/dy;
    for (k = 0; k < K+3; k++)
        for (j = 1; j < J+3; j++)
            Jy_yf(j,k) = -(BzN(j,k) - BzN(j-1,k))/dx;
    if (ywall == 1)   // no electron flux through the conductor (wall y-faces k = 1 bottom, k = K+1 top)
        for (j = 0; j < J+4; j++)
            Jy_yf(j,1) = Jy_yf(j,K+1) = 0.0;
}

void CENTPACK::pe_fluid_rhs(const doublearray3d& u_N, const doublearray3d& u_S,
    const doublearray3d& u_E, const doublearray3d& u_W,
    const doublearray2d& Jx_xf, const doublearray2d& Jy_yf,
    const double& gamma, const double& di, const double& dx, const double& dy,
    doublearray2d& Rs, doublearray2d& Re)
{
    long J = u_N.getIndex1Size() - 4;
    long K = u_N.getIndex2Size() - 4;
    long j, k;
    const double cH = gamma/(gamma - 1.0);
    doublearray2d Fs(J+4,K+4), Fe(J+4,K+4), Gs(J+4,K+4), Ge(J+4,K+4);

    // upwind by the Hall velocity -d_i J_n (n cancels: flux n s u_e = -d_i s J_n)
    auto face = [&](double Jn, double nL, double qL, double nR, double qR, double& fs, double& fe)
    {
        double sL = qL/nL, sR = qR/nR;
        double s, nn;
        if (-di*Jn >= 0.0) { s = sL; nn = nL; } else { s = sR; nn = nR; }
        fs = -di*Jn*s;
        // ORIGINAL (2026-11-20): n times too large (design 9.1)
        // fe = -di*Jn*cH*s*pow(nn, gamma);
        // NEW (2026-11-29): H_e u_e = -d_i J_n H_e/n, H_e = cH s n^gamma
        fe = -di*Jn*cH*s*pow(nn, gamma - 1.0);
    };
    // x-face (j+1/2, k): left u_E(j,k), right u_W(j+1,k)
    for (k = 2; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            face(Jx_xf(j,k), u_E(j,k,0), u_E(j,k,8), u_W(j+1,k,0), u_W(j+1,k,8), Fs(j,k), Fe(j,k));
    // y-face (j, k+1/2): bottom u_N(j,k), top u_S(j,k+1)
    for (k = 1; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            face(Jy_yf(j,k), u_N(j,k,0), u_N(j,k,8), u_S(j,k+1,0), u_S(j,k+1,8), Gs(j,k), Ge(j,k));
    for (k = 2; k < K+2; k++)
        for (j = 2; j < J+2; j++)
        {
            Rs(j,k) = -(Fs(j,k) - Fs(j-1,k))/dx - (Gs(j,k) - Gs(j,k-1))/dy;
            Re(j,k) = -(Fe(j,k) - Fe(j-1,k))/dx - (Ge(j,k) - Ge(j,k-1))/dy;
        }
}

double CENTPACK::pe_heat_cell(const doublearray3d& B, const double& eta, const double& eta_H,
    const double& dx, const double& dy, const long& a, const long& b)
{
    // compact J: Jz at node (j+1/2,k+1/2) [index (j,k)], Jy at x-face (j+1/2,k), Jx at y-face (j,k+1/2)
    auto Jz = [&](long jj, long kk) { return (B(jj+1,kk,1) - B(jj,kk,1))/dx - (B(jj,kk+1,0) - B(jj,kk,0))/dy; };
    auto Jy = [&](long jj, long kk) { return -(B(jj+1,kk,2) - B(jj,kk,2))/dx; };
    auto Jx = [&](long jj, long kk) { return  (B(jj,kk+1,2) - B(jj,kk,2))/dy; };
    double q = 0.0;
    if (eta > 0.0)
    {
        double z = 0.25*(Jz(a-1,b-1)*Jz(a-1,b-1) + Jz(a,b-1)*Jz(a,b-1) + Jz(a-1,b)*Jz(a-1,b) + Jz(a,b)*Jz(a,b));
        double y = 0.5*(Jy(a-1,b)*Jy(a-1,b) + Jy(a,b)*Jy(a,b));
        double x = 0.5*(Jx(a,b-1)*Jx(a,b-1) + Jx(a,b)*Jx(a,b));
        q += eta*(x + y + z);
    }
    if (eta_H > 0.0)
    {
        // per lattice point: 1/2 sum over its 4 links of (difference/h)^2 (each link shared by 2 points)
        auto g2 = [&](int c, long jj, long kk)
        {
            auto f = [&](long u, long v) { return c == 0 ? Jx(u,v) : (c == 1 ? Jy(u,v) : Jz(u,v)); };
            double f0 = f(jj,kk), e = f(jj+1,kk) - f0, w = f0 - f(jj-1,kk), n = f(jj,kk+1) - f0, s = f0 - f(jj,kk-1);
            return 0.5*((e*e + w*w)/(dx*dx) + (n*n + s*s)/(dy*dy));
        };
        double z = 0.25*(g2(2,a-1,b-1) + g2(2,a,b-1) + g2(2,a-1,b) + g2(2,a,b));
        double y = 0.5*(g2(1,a-1,b) + g2(1,a,b));
        double x = 0.5*(g2(0,a,b-1) + g2(0,a,b));
        q += eta_H*(x + y + z);
    }
    return q;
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
