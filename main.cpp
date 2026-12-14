/*
 * QTIE - Quantum Time-dependent Isotope Engine 
 * Copyright (C) 2026 Kacper Śmieżewski
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include <iostream>
#include <complex>
#include <Eigen/Dense>
#include "Eigen/Core"
#include "dirac.h"
#include "numet.h"
#include <cmath>
#include <cstdio>

using namespace Eigen;
using namespace std;

struct PotConst {
    double hbar = 197.32698;        // MeV * fm
    double k = 1.4399645;  // MeV * fm
    double Z1 = 92.0;               // Uranium daughter
    double Z2 = 2.0;                // Alpha particle
    double meow = 3663.9;           // Reduced mass (MeV) for Pu-240 -> U-236 + alpha
    double beta2 = 0.215;
    double beta4 = 0.093;
    double Rd0 = 7.41;              // fm
    double Ralfa = 1.9;             // fm
    double a = 0.55;                // fm
    double v0 = 150.0;              // MeV
    int l = 0;
    double con = 2*meow/(hbar*hbar);
};


double potential(const PotConst& Vcon, double r, double theta) {
    double cosin = cos(theta);
    double cosin2 = cosin * cosin;
    double y20 = sqrt(5.0 / (16.0 * M_PI)) * (3.0 * cosin2 - 1.0);
    double y40 = (3.0 / (16.0 * sqrt(M_PI))) * (35.0 * cosin2 * cosin2 - 30.0 * cosin2 + 3.0);

    double R = Vcon.Rd0 * (1.0 + Vcon.beta2 * y20 + Vcon.beta4 * y40) + Vcon.Ralfa;

    // Coulomb potential
    double Vc = Vcon.Z1 * Vcon.Z2 * Vcon.k;
    if (r <= R) {
        Vc *= (1.0 / (2.0 * R)) * (3.0 - (r * r) / (R * R));
    } else {
        double ratio = Vcon.Rd0 / r;
        double s = 1.0
                 + (3.0 / 5.0) * ratio * ratio * Vcon.beta2 * y20
                 + (1.0 / 3.0) * std::pow(ratio, 4) * Vcon.beta4 * y40;
        Vc *= s / r;
    }

    // Woods-Saxon nuclear potential
    double Vw = -Vcon.v0 / (1.0 + std::exp((r - R) / Vcon.a));

    // Centrifugal potential
    double Vcfg = 0.0;
    //0 div safety
    if (Vcon.l > 0 && r > 1e-12) {
        Vcfg = (Vcon.hbar * Vcon.hbar * Vcon.l * (Vcon.l + 1)) / (2.0 * Vcon.meow * r * r);
    }

    return Vc + Vw + Vcfg;
}








int main (int argc, char *argv[]) {
  std::cout<<"---------------------------------------\n";
  std::cout<<" Quantum Time-dependent Isotope Engine\n";
  std::cout<<"---------------------------------------\n";


  PotConst Vtot;

  const Eigen::Index angles = 666;
  VectorXd theta = VectorXd::LinSpaced(angles, 0, M_PI/2.0);

  complex<double> E(4.20, 0.0);
  double dr = 0.01;
  Index steps = 8000;


  Dirac y0(angles);
  Dirac y1(angles, std::pow(dr, Vtot.l + 1));

  auto g = [&](Eigen::Index step) -> VectorXcd{
    double r = (step == 0) ? dr : step * dr;
    Dirac k2=angles;
    for (Eigen::Index j = 0; j < angles; ++j) {
        double V = potential(Vtot, r, theta(j));
        k2.set(j, Vtot.con * (E - V));
    }
    return k2.ket();
  };


  auto matrix = numerov(y0.ket(),y1.ket(),g,dr,steps);

FILE* gp = popen("gnuplot", "w");
if (!gp) {
    std::cerr << "Failed to open gnuplot pipe.\n";
    return 1;
}

std::fprintf(gp, "$vol << EOD\n");
double limit = 15.0; // fm (-15 to +15 fm)
double step  = 0.75; // fm grid spacing

for (double x = -limit; x <= limit; x += step) {
    for (double y = -limit; y <= limit; y += step) {
        for (double z = -limit; z <= limit; z += step) {
            double r = std::sqrt(x * x + y * y + z * z);
            if (r > limit || r < 1e-6) continue;

            // Cut away the front octant so the interior well is visible
            if (x > 0.0 && y < 0.0 && z > 0.0) continue;

            // z is the nuclear symmetry axis
            double theta_3d = std::acos(z / r);
            double V = potential(Vtot, r, theta_3d);

            std::fprintf(gp, "%.3f %.3f %.3f %.3f\n", x, y, z, V);
        }
    }
}
std::fprintf(gp, "EOD\n");

std::fprintf(gp,
    "set terminal x11 size 1000,800 enhanced font 'Sans,11'\n"
    "set title 'Pu 3D Deformed Potential V(x, y, z) [MeV]'\n"
    "set xlabel 'x [fm]'\n"
    "set ylabel 'y [fm]'\n"
    "set zlabel 'z [fm]'\n"
    "set cblabel 'V [MeV]'\n"
    "set view equal xyz\n"            // True 1:1:1 aspect ratio so deformation isn't distorted
    "set palette rgbformulae 33,13,10\n"
    "set cbrange [-140:35]\n"
    "set ticslevel 0\n"
    "splot $vol using 1:2:3:4 with points pt 7 ps 0.85 palette notitle\n"
    "pause mouse close\n"             // Keeps interactive mouse rotation alive until window closes
);

std::fflush(gp);
pclose(gp);
  return 0;
}
