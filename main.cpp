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
  std::cout<<" Quantum Time-independent Isotope Engine\n";
  std::cout<<"---------------------------------------\n";

  PotConst Vtot;  

  //2PI circle
  const Eigen::Index angles = 360;
  VectorXd theta = VectorXd::LinSpaced(angles, 0.0, 2.0 * M_PI);

    // Arbitrary alpha energy (e.g., 5.26 MeV)
  complex<double> E(5.26, 0.0);
  double dr = 0.01;
  Index steps = 8000; // r_max = 80 fm (well past the ~50.4 fm turning point)

  //starting vector for Θ
  Dirac y0(angles);
  Dirac y1(angles, std::pow(dr, Vtot.l + 1));

  auto g = [&](Eigen::Index step) -> VectorXcd {
      double r = (step == 0) ? dr : step * dr;
      Dirac k2(angles);
      for (Eigen::Index j = 0; j < angles; ++j) {
          double V = potential(Vtot, r, theta(j));
          k2.set(j, Vtot.con * (E - V));
      }
      return k2.ket();
    };

    // |u(r,Θ)> = r |ѱ(r,Θ)>
    MatrixXcd u = numerov(y0.ket(), y1.ket(), g, dr, steps);

    // Normalize each angle inside the nuclear well (0 to 10 fm)
    // so all orientations start on an equal amplitude scale
    Index idx_well = static_cast<Index>(10.0 / dr);
    for (Index j = 0; j < angles; ++j) {
        double norm_sq = u.row(j).head(idx_well).squaredNorm() * dr;
        if (norm_sq > 0.0) {
            u.row(j) /= std::sqrt(norm_sq);
        }
    }

    // Pipe wavefunction to gnuplot (interactive x11)
    FILE* gp = popen("gnuplot", "w");
    if (!gp) {
        std::cerr << "Failed to open gnuplot pipe.\n";
        return 1;
    }

    std::fprintf(gp, "$wave << EOD\n");
    for (Index j = 0; j < angles; ++j) {
        double c = std::cos(theta(j));
        double s = std::sin(theta(j));
        for (Index i = 1; i < steps; i += 40) { // 200 radial points out to 80 fm
            double r = i * dr;
            double z   = r * c;
            double rho = r * s;
            double log_u = std::abs(u(j, i));
            //double log_u = std::log10(std::abs(u(j, i)) + 1e-300);
            double re_u  = u(j, i).real();

            std::fprintf(gp, "%.4f %.4f %.6f %.6e\n", z, rho, log_u, re_u);
        }
        std::fprintf(gp, "\n");
    }
    std::fprintf(gp, "EOD\n");

    std::fprintf(gp,
        "set terminal x11 size 1000,800 enhanced font 'Sans,11'\n"
        "set title 'Alpha Wavefunction log10|u(z, ρ)| at E = %.2f MeV'\n"
        "set xlabel 'z [fm]'\n"
        "set ylabel '$\rho$ [fm]'\n"
        "set zlabel 'log10|u|' rotate by 90\n"
        "set view equal xy\n"
        "set pm3d at sb depthorder\n"
        "set palette rgbformulae 33,13,10\n"
        "splot $wave using 1:2:3 with pm3d notitle\n"
        "pause mouse close\n",
        E.real()
    );

    std::fflush(gp);
    pclose(gp);


  return 0;
}
