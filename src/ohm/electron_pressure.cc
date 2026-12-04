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
//   pe_hall_stage   NEW (2026-11-29, design 9.2): the consistent Hall transport per EM stage. It replaces pe_edge_field
//                   (E_pe = M^T G) and pe_fluid_rhs (the Hall flux of n s_e moves into the EM sub-cycle); both are kept,
//                   unused by the step, for reference.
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

// NEW (2026-12-03): pe_hyper_flux_div moved unchanged to src/ohm/hyper_resistivity.cc (REGEN2d layout)
// ORIGINAL (v0.2):
// // NEW (2026-11-24): hyper-resistive energy flux for e_f (design 3.1). D = -div F, F = -eta_H grad P,
// // P = 1/2 A[|J^c|^2] per cell (as the eta part of pe_heat_cell), on cells 2..J+1, 2..K+1; wall y-faces zero.
// void CENTPACK::pe_hyper_flux_div(const doublearray3d& B, const double& eta_H, const double& dx, const double& dy,
//     const int& ywall, doublearray2d& D)
// {
//     long J = B.getIndex1Size() - 4;
//     long K = B.getIndex2Size() - 4;
//     long j, k;
//     doublearray2d P(J+4,K+4), F(J+4,K+4), G(J+4,K+4);
//     for (k = 1; k < K+3; k++)
//         for (j = 1; j < J+3; j++)
//             P(j,k) = 0.5*pe_heat_cell(B, 1.0, 0.0, dx, dy, j, k);
//     for (k = 2; k < K+2; k++)
//         for (j = 1; j < J+2; j++)
//             F(j,k) = -eta_H*(P(j+1,k) - P(j,k))/dx;
//     for (k = 1; k < K+2; k++)
//         for (j = 2; j < J+2; j++)
//             G(j,k) = -eta_H*(P(j,k+1) - P(j,k))/dy;
//     if (ywall == 1)
//         for (j = 2; j < J+2; j++)
//             G(j,1) = G(j,K+1) = 0.0;
//     for (k = 2; k < K+2; k++)
//         for (j = 2; j < J+2; j++)
//             D(j,k) = -(F(j,k) - F(j-1,k))/dx - (G(j,k) - G(j,k-1))/dy;
// }

// NEW (2026-11-29): consistent Hall transport (design 9.2), one EM stage. From the stage state un (n frozen, n s_e and
// Bz at the stage) on a uniform mesh:
//   J_n  on the fluid faces = M J^c (pe_face_current: 4-point average of the compact current)
//   F_s  = -d_i J_n s^up            Hall flux of n s_e, s^up = upwind reconstructed s_e (minmod3, alpha)
//   G    = -d_i s^up (phi_R - phi_L)/h,  phi = n^{gamma-1}/(gamma-1), so phi_R F_s - phi_L F_s = h J_n G per face
//   E_pe = M^T G                     Ex on y-faces (component 0), Ey on x-faces (component 1), interior edges only
//   Rq   = -div F_s                  rate of n s_e
//   Ref  = phi Rq - A[J^c.E_pe]      e_f rate beside the exchange Q: Q books the E_pe work on the edges (A[.] as
//                                    efb_JE), Ref moves it to where phi Rq puts it. Ref sums to zero (summation by
//                                    parts through M), so it is -div X of a conservative 3x3-stencil flux X (9.2 step 5,
//                                    with F_e = phibar F_s + X folded in).
// Walls (ywall = 1): J_n and F_s on the wall y-faces from the mirrored Bz (design 10.1a; before 2026-12-01 J_n = F_s = 0),
// G = 0 there, Ex on the wall edges = gradient part only (design 10.1;
// before 2026-12-01 Ex = 0 there, as in C_flux_em).
void CENTPACK::pe_hall_stage(const doublearray3d& un, const double& gamma, const double& di, const double& alpha,
    const double& dx, const double& dy, const int& ywall, doublearray3d& E_pe, doublearray2d& Rq, doublearray2d& Ref)
{
    long J = un.getIndex1Size() - 4;
    long K = un.getIndex2Size() - 4;
    long j, k;
    const double g1 = gamma - 1.0;
    doublearray2d Jx(J+4,K+4), Jy(J+4,K+4);
    // ORIGINAL (2026-11-29):
    // pe_face_current(un, dx, dy, ywall, Jx, Jy);
    // NEW (2026-12-01): design 10.1a, the wall-face J_n is the current the field solver implies (from the mirrored
    // Bz ghosts), not zero: with J_n = 0 there, M J^c is not divergence-free in the wall row, Rq != 0 for uniform s_e,
    // and the wall-row s_e and battery feed back on Bz (unstable from round-off, problem 10)
    pe_face_current(un, dx, dy, 0, Jx, Jy);

    // reconstruction of n and q = n s_e (as reconstruction_2d_SD2 on a uniform mesh), cells 1..J+2, 1..K+2
    doublearray2d nE(J+4,K+4), nW(J+4,K+4), nN(J+4,K+4), nS(J+4,K+4), qE(J+4,K+4), qW(J+4,K+4), qN(J+4,K+4), qS(J+4,K+4);
    doublearray2d phi(J+4,K+4);
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+3; j++)
        {
            for (int c = 0; c < 2; c++)
            {
                const long l = c ? 8 : 0;
                double ux = minmod3(alpha*(un(j+1,k,l) - un(j,k,l))/dx, (un(j+1,k,l) - un(j-1,k,l))/(2.0*dx), alpha*(un(j,k,l) - un(j-1,k,l))/dx);
                double uy = minmod3(alpha*(un(j,k+1,l) - un(j,k,l))/dy, (un(j,k+1,l) - un(j,k-1,l))/(2.0*dy), alpha*(un(j,k,l) - un(j,k-1,l))/dy);
                doublearray2d& E = c ? qE : nE; doublearray2d& W = c ? qW : nW;
                doublearray2d& N = c ? qN : nN; doublearray2d& S = c ? qS : nS;
                E(j,k) = un(j,k,l) + 0.5*dx*ux; W(j,k) = un(j,k,l) - 0.5*dx*ux;
                N(j,k) = un(j,k,l) + 0.5*dy*uy; S(j,k) = un(j,k,l) - 0.5*dy*uy;
            }
            phi(j,k) = pow(un(j,k,0), g1)/g1;
        }

    // faces: x-face (j+1/2, k) j = 1..J+1, k = 1..K+2; y-face (j, k+1/2) j = 1..J+2, k = 1..K+1
    doublearray2d Fx(J+4,K+4), Gx(J+4,K+4), Fy(J+4,K+4), Gy(J+4,K+4);
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
            Fx(j,k) = Gx(j,k) = Fy(j,k) = Gy(j,k) = 0.0;
    auto sup = [&](double Jn, double nL, double qL, double nR, double qR) { return (-di*Jn >= 0.0) ? qL/nL : qR/nR; };
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+2; j++)
        {
            double s = sup(Jx(j,k), nE(j,k), qE(j,k), nW(j+1,k), qW(j+1,k));
            Fx(j,k) = -di*Jx(j,k)*s;
            Gx(j,k) = -di*s*(phi(j+1,k) - phi(j,k))/dx;
        }
    for (k = 1; k < K+2; k++)
        for (j = 1; j < J+3; j++)
        {
            double s = sup(Jy(j,k), nN(j,k), qN(j,k), nS(j,k+1), qS(j,k+1));
            Fy(j,k) = -di*Jy(j,k)*s;
            Gy(j,k) = -di*s*(phi(j,k+1) - phi(j,k))/dy;
        }
    // ORIGINAL (2026-11-29):
    // if (ywall == 1)
    //     for (j = 0; j < J+4; j++)
    //         Fy(j,1) = Fy(j,K+1) = Gy(j,1) = Gy(j,K+1) = 0.0;
    // NEW (2026-12-01): design 10.1a, the electron entropy crosses the wall with J_n (F_s kept); G = 0 there (phi even)
    if (ywall == 1)
        for (j = 0; j < J+4; j++)
            Gy(j,1) = Gy(j,K+1) = 0.0;

    // E_pe = M^T G on the edges the interior update reads (C_flux_em: Ey j = 1..J+1, k = 2..K+1; Ex j = 2..J+1, k = 1..K+1)
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
            E_pe(j,k,0) = E_pe(j,k,1) = E_pe(j,k,2) = 0.0;
    for (k = 2; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            E_pe(j,k,1) = 0.25*(Gy(j,k-1) + Gy(j,k) + Gy(j+1,k-1) + Gy(j+1,k));
    for (k = 1; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            E_pe(j,k,0) = 0.25*(Gx(j-1,k) + Gx(j,k) + Gx(j-1,k+1) + Gx(j,k+1));
    // ORIGINAL (2026-11-29):
    // if (ywall == 1)
    //     for (j = 0; j < J+4; j++)
    //         E_pe(j,1,0) = E_pe(j,K+1,0) = 0.0;
    // NEW (2026-12-01): design 10.1, the wall edges keep the gradient part of E_pe, -d/dx Psi, Psi = d_i s_e phi on the
    // first interior row (the conductor's potential cancels it, so it induces nothing); the battery part is shorted.
    // C_flux_em adds it back after its wall zeroing; J^c on a wall edge is zero (Bz even), so qd below is unchanged.
    if (ywall == 1)
    {
        for (j = 0; j < J+4; j++)
            E_pe(j,1,0) = E_pe(j,K+1,0) = 0.0;
        auto Psi = [&](long jj, long kk) { return di*(un(jj,kk,8)/un(jj,kk,0))*phi(jj,kk); };
        for (j = 2; j < J+2; j++)
        {
            E_pe(j,1,0)   = -(Psi(j+1,2) - Psi(j-1,2))/(2.0*dx);
            E_pe(j,K+1,0) = -(Psi(j+1,K+1) - Psi(j-1,K+1))/(2.0*dx);
        }
    }

    // rates per interior cell; edge work booked half to each adjacent cell, as efb_JE (qc, qd)
    auto qc = [&](long jj, long kk) { return -(un(jj+1,kk,6) - un(jj,kk,6))/dx*E_pe(jj,kk,1); };
    auto qd = [&](long jj, long kk) { return  (un(jj,kk+1,6) - un(jj,kk,6))/dy*E_pe(jj,kk,0); };
    for (k = 2; k < K+2; k++)
        for (j = 2; j < J+2; j++)
        {
            Rq(j,k)  = -(Fx(j,k) - Fx(j-1,k))/dx - (Fy(j,k) - Fy(j,k-1))/dy;
            Ref(j,k) = phi(j,k)*Rq(j,k) - (0.5*(qc(j,k) + qc(j-1,k)) + 0.5*(qd(j,k) + qd(j,k-1)));
        }
    // NEW (2026-12-01): design 10.1a, the electron enthalpy flux phi F_s through the wall stays in the wall-row e_f
    // (with the 10.1 gradient-part work, booked in efb_substep), so sum Ref = 0 and the total energy is exact
    if (ywall == 1)
        for (j = 2; j < J+2; j++)
        {
            Ref(j,2)   -= phi(j,2)*Fy(j,1)/dy;
            Ref(j,K+1) += phi(j,K+1)*Fy(j,K+1)/dy;
        }
}

// NEW (2026-12-01): PE_NOBAT=1 twin runs (design 10.2, validation iv). The gradient part of E_pe alone,
//   E = -grad Psi,  Psi = d_i s_e phi = d_i T_e/(gamma-1),
// with Psi at the cell corners (4-cell average), so the discrete curl is zero to round-off and no battery acts on B.
// Edges as pe_hall_stage: Ey on x-faces (component 1) j = 1..J+1, k = 2..K+1; Ex on y-faces (component 0)
// j = 2..J+1, k = 1..K+1. With walls the corner Psi on a wall is the wall-row Psi (even ghosts), so the wall Ex is the
// design 10.1 wall rule. Overwrites E_pe only; Rq and Ref keep the full E_pe (their energy sums stay exact).
void CENTPACK::pe_grad_field(const doublearray3d& un, const double& gamma, const double& di, const double& dx,
    const double& dy, doublearray3d& E_pe)
{
    long J = un.getIndex1Size() - 4;
    long K = un.getIndex2Size() - 4;
    long j, k;
    const double g1 = gamma - 1.0;
    doublearray2d Psi(J+4,K+4), Pc(J+4,K+4);
    for (k = 1; k < K+3; k++)
        for (j = 1; j < J+3; j++)
            Psi(j,k) = di*(un(j,k,8)/un(j,k,0))*pow(un(j,k,0), g1)/g1;
    for (k = 1; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            Pc(j,k) = 0.25*(Psi(j,k) + Psi(j+1,k) + Psi(j,k+1) + Psi(j+1,k+1));   // corner (j+1/2, k+1/2)
    for (k = 0; k < K+4; k++)
        for (j = 0; j < J+4; j++)
            E_pe(j,k,0) = E_pe(j,k,1) = 0.0;
    for (k = 2; k < K+2; k++)
        for (j = 1; j < J+2; j++)
            E_pe(j,k,1) = -(Pc(j,k) - Pc(j,k-1))/dy;
    for (k = 1; k < K+2; k++)
        for (j = 2; j < J+2; j++)
            E_pe(j,k,0) = -(Pc(j,k) - Pc(j-1,k))/dx;
}
