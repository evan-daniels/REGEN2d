////////////////////////////////////////////////////////////////////////////////
//
// CentPack -- A generic numerical solver for hyperbolic conservation
//             laws and related time dependent problems
//
// Copyright (C) 2005 Jorge Balbas and Eitan Tadmor
//
// This program is distributed freely for research and instructional use only.
// You may copy, modify,  and use this software for these non-commercial
// purposes, provided that the copyright notice and associated text is
// reproduced on all copies
// 
// This program is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the warranty of MERCHANTABILITY or FITNESS FOR A
// PARTICULAR PURPOSE.
//
// initial_conditions.cc
//
// Function called by cenatpack_main, problem specific.
//
// This function initializes the solution array with the initial conditions of 
// the problem to be solved
// 
// Input (passed by reference):
//
// (1) parameters -- a doublearray1d type variable holding additional parameters 
//					for the specific example
//
// (2) dx_cell -- a doublearray1d type variable holding the x-scale of each cell
//
// (3) dy_cell -- a doublearray1d type variable holding the y-scale of each cell
//
// (4) x_cell -- a doublearray1d type variable holding the x-coordinate of the 
//				 each cell's center
//
// (5) y_cell -- a doublearray1d type variable holding the y-coordinate of the 
//				 each cell's center
//
// (6) dx_interface -- distance between consecutive cell interfaces in 
//					  x-direction
//
// (7) dy_interface -- distance between consecutive cell interfaces in 
//					  y-direction
//
// (8) x -- a doublearray1d type variable holding the x-coordinate of the 
//		    cell interfaces
//
// (9) y -- a doublearray1d type variable holding the y-coordinate of the 
//		    cell interfaces
//
// Output (returned by reference):
//
// (1) un -- a doublearray3d type variable holding the conserved
//           quantities density, momentum (3 components), magnetic field
//           (3 components), and total energy over the entire soltion domain
//           at t=0
//
////////////////////////////////////////////////////////////////////////////////

#include "centpack_2d_FD2.h"
#include "centpack_2d_SD2.h"

using namespace std;

void CENTPACK::initial_conditions(doublearray3d& un, const doublearray1d& parameters, const doublearray1d& dx_cell, const doublearray1d& dy_cell, const doublearray1d& dx_interface, const doublearray1d& dy_interface, const doublearray1d& x_cell, const doublearray1d& y_cell, const doublearray1d& x, const doublearray1d& y)
{

  long J = un.getIndex1Size() - 4;
  long K = un.getIndex2Size() - 4;
  long L = un.getIndex3Size();
  long j, k, l;
  
  double I1, I2, I3, I4;
  double gamma = parameters(0);
  int problem = (int) parameters(1); // 0->OT, 1->Reconnection

  // ============================================================================
// problem 2: linear whistler / ion-cyclotron dispersion test
// ----------------------------------------------------------------------------
// Paste this block into initial_conditions.cc, BEFORE the existing branches
// (so problem == 2 does not fall through into the reconnection setup).
//
// Uniform plasma, B0 along x, small By made of modes k_m = m*2*pi/Lx (m = 1..M),
// v = 0, Bz = 0. In Hall MHD each mode splits into whistler (R) and
// ion-cyclotron (L) waves:
//     omega_R,L = k vA [ sqrt(1 + (k di/2)^2) +/- k di/2 ],   vA = B0/sqrt(rho0) = 1
// With di = 0 both collapse to Alfven waves (omega = k) and Bz stays zero.
//
// Uniform in y, so Bx = B0 and dBy/dy = 0: the CT face seeding gives div B = 0 exactly.
// ============================================================================

	if (problem == 2)
	{
		const double pi    = acos(-1.0);
		const double Lx    = 2.0*pi;     // MUST equal x_right - x_left in input_whistler
		const double rho0  = 1.0;
		const double p0    = 0.1;
		const double B0    = 1.0;
		const int    M     = 12;         // modes k = 1..12 (k di up to 6 at di = 0.5)
		const double eps   = 2.0e-4;     // amplitude per mode; total << B0 keeps it linear

		long Jt = un.getIndex1Size();    // includes ghost cells
		long Kt = un.getIndex2Size();

		for (long j = 0; j < Jt; j++)
		{
			// fixed pseudo-random phases: identical on every rank
			double by = 0.0;
			for (int m = 1; m <= M; m++)
				by += eps*cos(2.0*pi*m*x_cell(j)/Lx + 0.7*m*m);

			for (long k = 0; k < Kt; k++)
			{
				un(j,k,0) = rho0;
				un(j,k,1) = 0.0;
				un(j,k,2) = 0.0;
				un(j,k,3) = 0.0;
				un(j,k,4) = B0;
				un(j,k,5) = by;
				un(j,k,6) = 0.0;
				// CHECK: use the SAME energy formula as your reconnection branch
				// (this assumes U = p/(gamma-1) + rho v^2/2 + B^2/2)
				un(j,k,7) = p0/(gamma - 1.0) + 0.5*(B0*B0 + by*by);
			}
		}
		return;
	}

	// problem 3: resistive decay, periodic box [0,2pi]^2
	//   B = B0 (0, sin x, cos x), v = 0, rho = 1, p = p0
	//   |B| uniform -> force-free, so B decays as exp(-eta t) with p, v unchanged
	//   (plus Ohmic heating). Cell averages as in problem 0.
	if (problem == 3)
	{
		const double B0 = 1.0;
		const double p0 = 1.0;

		for (k = 0; k < K+4; k++)
		{
			for (j = 0; j < J+4; j++)
			{
				double By = -B0*(1.0/dx_cell(j))*(cos(x(j+1)) - cos(x(j)));   // <sin x>
				double Bz =  B0*(1.0/dx_cell(j))*(sin(x(j+1)) - sin(x(j)));   // <cos x>

				un(j,k,0) = 1.0;
				un(j,k,1) = 0.0;
				un(j,k,2) = 0.0;
				un(j,k,3) = 0.0;
				un(j,k,4) = 0.0;
				un(j,k,5) = By;
				un(j,k,6) = Bz;
				un(j,k,7) = p0/(gamma - 1.0) + 0.5*(By*By + Bz*Bz);
			}
		}
		return;
	}

	// NEW (2026-11-20): electron-pressure tests (L = 9, component 8 = n s_e = p_e n^{1-gamma}), docs/pe_design.md 7.
	//   Point values at cell centres. Box [0, 2pi]^2, periodic.
	// problem 4: battery. B = 0, v = 0, n = 1 + a cos x, T_e = T0 (1 + b cos y), p_i = P0 - n T_e (total p uniform)
	//   analytic  d_t Bz = -d_i (d_x n)(d_y T_e)/n = -d_i a b T0 sin x sin y/(1 + a cos x)
	// NEW (2026-11-29): problem 7, manufactured field for the Hall-consistency test (tests/test_pe_hall.sh), periodic
	//   n = 1 + 0.3 cos x cos 2y, s_e = 0.2 + 0.1 sin(x + y), Bz = sin x cos y (J in-plane, != 0), v = 0, Bx = By = 0
	if (problem == 7)
	{
		for (k = 0; k < K+4; k++)
			for (j = 0; j < J+4; j++)
			{
				double x = x_cell(j), y = y_cell(k);
				double n = 1.0 + 0.3*cos(x)*cos(2.0*y), s = 0.2 + 0.1*sin(x + y);
				for (l = 1; l < 7; l++) un(j,k,l) = 0.0;
				un(j,k,0) = n;
				un(j,k,6) = sin(x)*cos(y);
				un(j,k,7) = 1.0/(gamma - 1.0) + 0.5*un(j,k,6)*un(j,k,6);
				un(j,k,8) = n*s;
			}
		return;
	}
	// NEW (2026-12-01): benchmarks A and C (docs/pe_benchmarks.md). Mirrored Sod tubes in a periodic x box [0, 2]:
	//   inner x in [0.5, 1.5]: rho = 1, p = 1; outer: rho = 0.125 rho_mod, p = 0.1; v = 0, B = 0.
	//   p_e = Te_Ti/(1 + Te_Ti) p (parameters(10)), n s_e = p_e n^{1-gamma}. Point values at cell centres.
	// The input must have x_left = 0, x_right = 2. problem 8 (A): rho_mod = 1.
	// problem 9 (C): rho_mod = 1 + a sin(k (y - y0)), a = parameters(12), k = parameters(13) (the y box is 2 pi/k);
	//   parameters(14) = 1 is the control, rho_mod = 1 + a sin(2 pi (x - x0)) (modulated along x, periodic on the box).
	if (problem == 8 || problem == 9)
	{
		const long np = parameters.getIndex1Size();
		const double tt = (np > 10) ? parameters(10) : 1.0;
		const double a  = (problem == 9 && np > 12) ? parameters(12) : 0.0;
		const double kk = (np > 13) ? parameters(13) : 4.0;
		const bool ctrl = (np > 14) && (parameters(14) == 1.0);
		const double y0 = y_cell(2) - 0.5*dy_cell(2);   // y_bottom (y is not split over ranks)
		for (k = 0; k < K+4; k++)
			for (j = 0; j < J+4; j++)
			{
				double xc = x_cell(j), yc = y_cell(k);
				double xr = fmod(fmod(xc, 2.0) + 2.0, 2.0);   // position in the periodic box [0, 2) (input x_left = 0)
				bool inner = (xr > 0.5 && xr < 1.5);
				double mod = ctrl ? 1.0 + a*sin(2.0*M_PI*xr) : 1.0 + a*sin(kk*(yc - y0));
				double n = inner ? 1.0 : 0.125*mod, pr = inner ? 1.0 : 0.1;
				double pe = tt/(1.0 + tt)*pr;
				for (l = 1; l < 7; l++) un(j,k,l) = 0.0;
				un(j,k,0) = n;
				un(j,k,7) = pr/(gamma - 1.0);
				un(j,k,8) = pe*pow(n, 1.0 - gamma);
			}
		return;
	}
	if (problem == 4)
	{
		const double a = 0.2, b = 0.2, T0 = 0.1, P0 = 1.0;
		for (k = 0; k < K+4; k++)
			for (j = 0; j < J+4; j++)
			{
				double n = 1.0 + a*cos(x_cell(j)), Te = T0*(1.0 + b*cos(y_cell(k))), pe = n*Te;
				for (l = 1; l < 7; l++) un(j,k,l) = 0.0;
				un(j,k,0) = n;
				un(j,k,7) = P0/(gamma - 1.0);
				un(j,k,8) = pe*pow(n, 1.0 - gamma);
			}
		return;
	}
	// problem 5: barotropic. n = 1 + 0.3 cos x cos y, p_e = s0 n^gamma, p_i = 2 s0 n^gamma, B = 0, v = 0
	//   (flow develops; s_e stays s0 and the battery stays zero)
	// NEW (2026-12-01): problem 10, the same state with conducting y walls (cos y is even about y = 0 and 2 pi), for the
	//   wall rule of design 10.1: s_e uniform, so B_z must stay at round-off, wall rows included
	// ORIGINAL (2026-11-20):
	// if (problem == 5)
	if (problem == 5 || problem == 10)
	{
		// ORIGINAL (2026-11-20):
		// const double s0 = 0.3, Bx0 = 0.5;
		// NEW (2026-11-21): B = 0, so the Hall term (Jz x B_inplane gives Bz) cannot mask the battery
		const double s0 = 0.3, Bx0 = 0.0;
		for (k = 0; k < K+4; k++)
			for (j = 0; j < J+4; j++)
			{
				double n = 1.0 + 0.3*cos(x_cell(j))*cos(y_cell(k));
				for (l = 1; l < 7; l++) un(j,k,l) = 0.0;
				un(j,k,0) = n;
				un(j,k,4) = Bx0;
				un(j,k,7) = 3.0*s0*pow(n, gamma)/(gamma - 1.0) + 0.5*Bx0*Bx0;
				un(j,k,8) = s0*n;
			}
		return;
	}
	// problem 6: oblique linear waves. n = 1, B0 = (cos 60, sin 60, 0), total p = 0.5 (beta = 1),
	//   p_e = Te_Ti/(1 + Te_Ti) p; modes k = 1..8 along x in vx, vz, By, Bz (fixed phases, eps each)
	if (problem == 6)
	{
		const double pi = acos(-1.0), th = pi/3.0, B0 = 1.0, p0 = 0.5, eps = 1.0e-4;
		const double tt = (parameters.getIndex1Size() > 10) ? parameters(10) : 0.0;
		for (k = 0; k < K+4; k++)
			for (j = 0; j < J+4; j++)
			{
				double vx = 0.0, vz = 0.0, by = 0.0, bz = 0.0, xc = x_cell(j);
				for (int m = 1; m <= 8; m++)
				{
					vx += eps*cos(m*xc + 0.7*m*m);
					vz += eps*cos(m*xc + 1.3*m);
					by += eps*cos(m*xc + 0.4*m*m + 1.0);
					bz += eps*cos(m*xc + 2.1*m);
				}
				double bx = B0*cos(th), byt = B0*sin(th) + by;
				un(j,k,0) = 1.0;
				un(j,k,1) = vx; un(j,k,2) = 0.0; un(j,k,3) = vz;
				un(j,k,4) = bx; un(j,k,5) = byt; un(j,k,6) = bz;
				un(j,k,7) = p0/(gamma - 1.0) + 0.5*(vx*vx + vz*vz) + 0.5*(bx*bx + byt*byt + bz*bz);
				if (L > 8) un(j,k,8) = tt/(1.0 + tt)*p0;
			}
		return;
	}

  if (problem == 0)
  {

	for (k = 0; k < K+4; k++)
	{
		for (j = 0; j < J+4; j++)
		{
			un(j,k,0) = pow(gamma,2.0);
			un(j,k,1) = un(j,k,0)*(1.0/dy_cell(k))*(cos(y(k+1)) - cos(y(k)));
			un(j,k,2) = -un(j,k,0)*(1.0/dx_cell(j))*(cos(x(j+1)) - cos(x(j)));
			un(j,k,3) = 0.0;
			un(j,k,4) = (1.0/dy_cell(k))*(cos(y(k+1)) - cos(y(k)));
			un(j,k,5) = (-1.0/(2.0*dx_cell(j)))*(cos(2.0*x(j+1)) - cos(2.0*x(j)));
			un(j,k,6) = 0.0;
			
			I1 = -(0.125/dy_cell(k))*(un(j,k,0) + 1.0)*(sin(2.0*y(k+1)) - sin(2.0*y(k)));
			I2 = -(0.125/dx_cell(j))*un(j,k,0)*(sin(2.0*x(j+1)) - sin(2.0*x(j)));
			I3 = -(0.0625/dx_cell(j))*(sin(4.0*x(j+1)) - sin(4.0*x(j)));
			un(j,k,7) = 3.0 + 0.5*un(j,k,0) + I1 + I2 + I3;
		}
	}
}

else if (problem == 1)
{
    // double B0     = 1.0;
    // double n0     = 1.0;
    // // double nb     = 0.2; original && also the GEM value
    // double nb = 0.5; // Why did we use this?
    // double lambda = 0.5;
    // double psi0   = 0.1;
    // double Lx     = 19.6;
    // double Ly     = 19.6;

	// GEM challenge (Birn et al. 2001): lengths in d_i, time in 1/Omega_ci, B in B0
    double B0     = 1.0;
    double n0     = 1.0;
    double nb     = 0.2;     // GEM background density
    double lambda = 0.5;
    double psi0   = 0.1;
    double Lx     = 25.6;    // MUST equal x_right - x_left
    double Ly     = 12.8;    // MUST equal y_top  - y_bottom

    for (k = 0; k < K+4; k++)
    {
      for (j = 0; j < J+4; j++)
      {
        double xc = x_cell(j);
        double yc = y_cell(k);

        double rho = n0 / pow(cosh(yc / lambda), 2.0) + nb;
        double p   = 0.5 * rho;
        double vx  = 0.0, vy = 0.0, vz = 0.0;

        double Bx = B0 * tanh(yc / lambda)
                    - psi0 * (M_PI / Ly) * cos(2.0*M_PI*xc / Lx) * sin(M_PI*yc / Ly);
        double By = psi0 * (2.0*M_PI / Lx) * sin(2.0*M_PI*xc / Lx) * cos(M_PI*yc / Ly);
        double Bz = 0.0;

        double U = p / (gamma - 1.0)
                 + 0.5 * rho * (vx*vx + vy*vy + vz*vz)
                 + 0.5 * (Bx*Bx + By*By + Bz*Bz);

        un(j,k,0) = rho;
        un(j,k,1) = rho * vx;
        un(j,k,2) = rho * vy;
        un(j,k,3) = rho * vz;
        un(j,k,4) = Bx;
        un(j,k,5) = By;
        un(j,k,6) = Bz;
        un(j,k,7) = U;
      }
    }
}
}