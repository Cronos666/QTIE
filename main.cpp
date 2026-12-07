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
#include "dirac.h"
#include <cmath>
#include <vector>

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
  return 0;


  PotConst Vtot;

  const Eigen::Index angles = 20;
  VectorXd theta = VectorXd::LinSpaced(angles, 0, M_PI/2.0);

  complex<double> E(4.20, 0.0);
  double dr = 0.01;
  Index steps = 8000;


  Dirac y0(angles);
  Dirac y1(angles, std::pow(dr, Vtot.l + 1));

  auto g_func = [&](Eigen::Index step) -> Dirac {
    double r = (step == 0) ? dr : step * dr;
    Dirac k2=angles;
    for (Eigen::Index j = 0; j < angles; ++j) {
        double V = potential(Vtot, r, theta(j));
        k2.set(j, Vtot.con * (E - V));
    }
    return k2;
  };


 // matrix = numerov(y0,y1


}
