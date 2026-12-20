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

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
#include <Eigen/Dense>
#include <cstdlib>
#include "dirac.h"
#include "numet.h"
#include "plotter.h"

using namespace Eigen;
using namespace std;

struct PotConst {
    double hbar = 197.32698;        // hbar * c [MeV * fm]
    double k = 1.4399645;           // e^2 / (4 * pi * eps0) [MeV * fm]
    double Z1 = 92.0;               // Uranium daughter
    double Z2 = 2.0;                // Alpha particle
    double meow = 3663.6;           // Reduced mass (MeV) for Pu-239 -> U-236 + alpha
    double beta2 = 0.215;
    double beta4 = 0.093;
    double Rd0 = 7.41;              // fm
    double Ralfa = 1.9;             // fm
    double a = 0.55;                // fm
    double v0 = 150.0;              // MeV
    int l = 0;
    double con = 2.0 * meow / (hbar * hbar);
    double S_alpha = 1.0;           // Preformation factor (1.0 = bare WKB, ~0.001-0.01 for even-even, smaller for odd-A)
};


double potential(const PotConst& Vcon, double r, double theta) {
    double cosin = std::cos(theta);
    double cosin2 = cosin * cosin;
    double y20 = std::sqrt(5.0 / (16.0 * M_PI)) * (3.0 * cosin2 - 1.0);
    double y40 = (3.0 / (16.0 * std::sqrt(M_PI))) * (35.0 * cosin2 * cosin2 - 30.0 * cosin2 + 3.0);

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
    if (Vcon.l > 0 && r > 1e-12) {
        Vcfg = (Vcon.hbar * Vcon.hbar * Vcon.l * (Vcon.l + 1)) / (2.0 * Vcon.meow * r * r);
    }

    return Vc + Vw + Vcfg;
}


// Locate inner barrier turning point r2 where V(r, theta) crosses from < E to >= E.
// Returns -1 if not found below idx_far.
Index find_inner_turning_point(const PotConst& Vtot,
                               double th,
                               double E_real,
                               double dr,
                               Index idx_far) {
    double prev = potential(Vtot, dr, th) - E_real;
    for (Index i = 2; i < idx_far; ++i) {
        double curr = potential(Vtot, i * dr, th) - E_real;
        if (prev < 0.0 && curr >= 0.0) {
            return i;
        }
        prev = curr;
    }
    return -1;
}


// Replace the exponentially growing outward barrier tail past r2 with a decaying
// inward tail, then continue outward from r_far across the outer turning point r3.
template <typename GFunc>
void stitch_inward_tail(MatrixXcd& u,
                        const PotConst& Vtot,
                        const VectorXd& theta,
                        complex<double> E,
                        double dr,
                        Index idx_far,
                        GFunc&& g) {
    const Index angles = u.rows();
    const Index steps  = u.cols();
    if (idx_far < 2 || idx_far >= steps) {
        std::cerr << "Warning: invalid idx_far = " << idx_far << " for inward stitching.\n";
        return;
    }

    // Find inner turning point r2 for every angle
    std::vector<Index> idx_m(angles, -1);
    Index idx_start = idx_far - 1;
    bool any_found = false;

    for (Index j = 0; j < angles; ++j) {
        Index m = find_inner_turning_point(Vtot, theta(j), E.real(), dr, idx_far);
        idx_m[j] = m;
        if (m >= 2) {
            any_found = true;
            idx_start = std::min(idx_start, m - 1);
        }
    }

    if (!any_found) {
        std::cerr << "Warning: no inner turning points found below r_far = "
                  << idx_far * dr << " fm.\n";
        return;
    }
    if (idx_m[0] < 0) {
        std::cerr << "Warning: inner turning point r2 not found below r_far = "
                  << idx_far * dr << " fm at pole.\n";
    }

    // Seed decaying inward solution at r_far and r_far - dr
    const double r_far_actual = idx_far * dr;
    VectorXcd y_in0(angles);
    VectorXcd y_in1(angles);
    bool warned_non_barrier = false;

    for (Index j = 0; j < angles; ++j) {
        double V_far = potential(Vtot, r_far_actual, theta(j));
        if (!warned_non_barrier && V_far <= E.real()) {
            std::cerr << "Warning: V(r_far) <= Re(E) at angle index " << j
                      << " (r_far = " << r_far_actual << " fm is not inside the barrier).\n";
            warned_non_barrier = true;
        }
        // Principal root has Re(kappa_far) > 0 for V_far > Re(E) (supports complex E)
        complex<double> kappa_far = std::sqrt(Vtot.con * (complex<double>(V_far, 0.0) - E));
        y_in0(j) = 1e-12;
        y_in1(j) = 1e-12 * std::exp(kappa_far * dr);
    }

    // Run numerov() backward from r_far down to idx_start
    const Index n_in = idx_far - idx_start + 1;
    auto g_in = [&](Eigen::Index k) -> VectorXcd {
        return g(idx_far - k);
    };
    MatrixXcd u_in = numerov(y_in0, y_in1, g_in, dr, n_in);

    // Report log-derivative mismatch at the pole before overwriting u
    if (idx_m[0] >= 2) {
        Index m0  = idx_m[0];
        Index km0 = idx_far - m0;
        if (std::abs(u(0, m0)) > 1e-300 && std::abs(u_in(0, km0)) > 1e-300) {
            complex<double> dlog_out = (u(0, m0 + 1) - u(0, m0 - 1)) / (2.0 * dr * u(0, m0));
            complex<double> dlog_in  = (u_in(0, km0 - 1) - u_in(0, km0 + 1)) / (2.0 * dr * u_in(0, km0));
            std::cout << "Pole r2 = " << m0 * dr << " fm | dlog mismatch = "
                      << (dlog_out - dlog_in).real() << " fm^-1\n";
        }
    }

    // Match amplitude at each angle's r2 and replace the outward exterior blowup
    for (Index j = 0; j < angles; ++j) {
        Index m = idx_m[j];
        if (m < 2) continue;

        Index km = idx_far - m;
        complex<double> val_in = u_in(j, km);
        if (!std::isfinite(val_in.real()) || !std::isfinite(val_in.imag()) ||
            std::abs(val_in) <= 1e-300) {
            std::cerr << "Warning: inward stitching failed at angle index " << j << "\n";
            continue;
        }

        complex<double> scale = u(j, m) / val_in;
        for (Index i = m + 1; i <= idx_far; ++i) {
            u(j, i) = scale * u_in(j, idx_far - i);
        }
    }

    // Continue outward from r_far - 1 to steps - 1 (oscillatory region past r3)
    const Index n_out = steps - (idx_far - 1);
    if (n_out > 2) {
        VectorXcd y_out0 = u.col(idx_far - 1);
        VectorXcd y_out1 = u.col(idx_far);
        auto g_out = [&](Eigen::Index k) -> VectorXcd {
            return g((idx_far - 1) + k);
        };
        MatrixXcd u_out = numerov(y_out0, y_out1, g_out, dr, n_out);
        u.rightCols(n_out) = u_out;
    }
}


// Global 3D normalization integral over the sphere r in [0, r_norm]
double compute_3d_norm(const MatrixXcd& u,
                       const VectorXd& theta,
                       double dr,
                       double dtheta,
                       Index idx_norm) {
    const Index angles = u.rows();
    double total = 0.0;

    for (Index j = 0; j < angles; ++j) {
        // Radial integral: int_0^{r_norm} |u(r, theta_j)|^2 dr (trapezoidal rule)
        double radial_int = 0.5 * std::norm(u(j, 0)) + 0.5 * std::norm(u(j, idx_norm));
        for (Index i = 1; i < idx_norm; ++i) {
            radial_int += std::norm(u(j, i));
        }
        radial_int *= dr;

        // Angular weight: pi * |sin(theta)| * dtheta over [0, 2*pi]
        // (equivalent to 2*pi * sin(theta) over [0, pi] by top-bottom symmetry)
        double w_th = (j == 0 || j == angles - 1) ? 0.5 : 1.0;
        total += w_th * M_PI * std::abs(std::sin(theta(j))) * radial_int * dtheta;
    }

    return total;
}


// Convert reduced wavefunction u(r, theta) = r * psi(r, theta) to psi(r, theta)
MatrixXcd to_wavefunction(const MatrixXcd& u, double dr, int l) {
    const Index steps = u.cols();
    MatrixXcd psi(u.rows(), steps);

    if (steps > 1) {
        RowVectorXd r_vec = RowVectorXd::LinSpaced(steps, 0.0, (steps - 1) * dr);
        psi.rightCols(steps - 1).array() = u.rightCols(steps - 1).array().rowwise()
                                         / r_vec.tail(steps - 1).cast<complex<double>>().array();
    }

    // Handle r = 0 safely (for l = 0, limit of u(r)/r as r -> 0 is finite)
    if (l == 0 && steps > 1) {
        psi.col(0) = u.col(1) / dr;
    } else {
        psi.col(0).setZero();
    }

    return psi;
}


double compute_half_life(const PotConst& Vtot,
                         const VectorXd& theta,
                         double E_MeV,
                         double dr,
                         Index steps) {
    constexpr double c_fm_per_s = 2.99792458e23; // speed of light in fm/s
    const Index angles = theta.size();
    const double dtheta = (theta(angles - 1) - theta(0)) / (angles - 1);

    // Asymptotic alpha velocity v = c * sqrt(2 E / mu) [fm/s]
    const double v_out = c_fm_per_s * std::sqrt(2.0 * E_MeV / Vtot.meow);

    double lambda_total = 0.0;
    double weight_total = 0.0;

    for (Index j = 0; j < angles; ++j) {
        double th = theta(j);
        // Only integrate over [0, pi] to avoid double-counting
        if (th > M_PI + 1e-12) break;

        // Find inner turning point r2 and outer turning point r3
        Index i2 = find_inner_turning_point(Vtot, th, E_MeV, dr, steps - 1);
        if (i2 < 2) continue;

        Index i3 = -1;
        double prev = potential(Vtot, i2 * dr, th) - E_MeV;
        for (Index i = i2 + 1; i < steps; ++i) {
            double curr = potential(Vtot, i * dr, th) - E_MeV;
            if (prev >= 0.0 && curr < 0.0) {
                i3 = i;
                break;
            }
            prev = curr;
        }
        if (i3 < 0) continue;

        // WKB Gamow integral G = int_{r2}^{r3} sqrt(2*mu/hbar^2 * (V - E)) dr
        double gamow = 0.0;
        for (Index i = i2; i <= i3; ++i) {
            double diff = potential(Vtot, i * dr, th) - E_MeV;
            if (diff > 0.0) {
                double kappa = std::sqrt(Vtot.con * diff);
                double w_r = (i == i2 || i == i3) ? 0.5 : 1.0;
                gamow += w_r * kappa * dr;
            }
        }

        double P_theta = std::exp(-2.0 * gamow);
        double r2 = i2 * dr;
        double f_theta = v_out / (2.0 * r2); // assault frequency [s^-1]
        double lambda_theta = f_theta * P_theta;

        double w_th = (j == 0 || std::abs(th - M_PI) < 1e-6) ? 0.5 : 1.0;
        double sin_w = w_th * std::sin(th) * dtheta;
        lambda_total += lambda_theta * sin_w;
        weight_total += sin_w;
    }

    if (weight_total <= 0.0 || lambda_total <= 0.0) return -1.0;
    double lambda_avg = (lambda_total / weight_total) * Vtot.S_alpha;
    return std::log(2.0) / lambda_avg; // half-life in seconds
}


int main(int argc, char* argv[]) {
    if (argc<6){
      cout<<"You need to specify at least 5 arguments!\n";
      cout<<"qtie {well depth} {alpha energy} {quantum number} {3d plot (Y/N)} {|psi|^2 plot (Y/N)} {plot range} {Preformation factor}\n";
      return -1;
    }
    std::cout << "---------------------------------------\n";
    std::cout << " Quantum Time-independent Isotope Engine\n";
    std::cout << "---------------------------------------\n";

    PotConst Vtot;

    char* end = nullptr;
    Vtot.v0=strtod(argv[1],&end);
    double e_re=strtod(argv[2],&end);
    Vtot.l=strtod(argv[3],&end);
    bool d3      = (std::strcmp(argv[4], "Y") == 0);
    bool modpsi  = (std::strcmp(argv[5], "Y") == 0);
    
    if (argc>6){Vtot.S_alpha=strtod(argv[6], &end);}

    // 2*PI circle
    const Eigen::Index angles = 360;
    VectorXd theta = VectorXd::LinSpaced(angles, 0.0, 2.0 * M_PI);
    const double dtheta = (2.0 * M_PI) / (angles - 1);

    // Arbitrary alpha energy (e.g., 5.26 MeV)
    complex<double> E(e_re, 0);
    double dr = 0.01;
    Index steps = 20000; // r_max = 80 fm (well past the ~50.4 fm turning point)

    // Starting vectors for theta
    Dirac y0(angles);
    Dirac y1(angles, std::pow(dr, Vtot.l + 1));

    auto g = [&](Eigen::Index step) -> VectorXcd {
        double r = step * dr;
        Dirac k2(angles);
        for (Eigen::Index j = 0; j < angles; ++j) {
            double V = potential(Vtot, r, theta(j));
            k2.set(j, Vtot.con * (E - V));
        }
        return k2.ket();
    };

    // |u(r, theta)> = r |psi(r, theta)>
    MatrixXcd u = numerov(y0.ket(), y1.ket(), g, dr, steps);

    // 1. Stitch outward u(0 -> r2) with decaying inward tail via numerov(),
    //    then continue outward from r_far across the outer turning point r3
    const double r_norm = 15.0; // fm (normalization sphere radius)
    const double r_far  = 50.0; // fm (just inside the ~50.3 fm outer turning point)
    
    double r_plot = 180.0; // fm (plotting radius, includes outside the barrier)
    if (argc>7){ r_plot = strtod(argv[7], &end);}
    
    const Index idx_far  = std::min(steps - 1, static_cast<Index>(std::llround(r_far / dr)));
    const Index idx_norm = std::min(idx_far,   static_cast<Index>(std::llround(r_norm / dr)));

    stitch_inward_tail(u, Vtot, theta, E, dr, idx_far, g);

    // 2. Global 3D normalization over r in [0, r_norm]
    double N = compute_3d_norm(u, theta, dr, dtheta, idx_norm);
    if (!std::isfinite(N) || N <= 0.0) {
        std::cerr << "Warning: invalid global norm N = " << N << "\n";
        return 1;
    }
    u /= std::sqrt(N);
    double check = compute_3d_norm(u, theta, dr, dtheta, idx_norm);
    std::cout << "Global N (before) = " << N << " | 3D integral (after) = " << check << "\n";

    // 3. Convert u(r, theta) to psi(r, theta) = u / r
    MatrixXcd psi = to_wavefunction(u, dr, Vtot.l);


    double T_half_s = compute_half_life(Vtot, theta, E.real(), dr, steps);
    double T_half_yr = T_half_s / (365.25 * 24.0 * 3600.0);
    cout << "Half-life T_1/2 = " << T_half_s << " s ("<< T_half_yr << " years)\n";

    // 3D probability density |psi(x, y, z)|^2
    if (d3){plot_wave3d(psi, dr, dtheta, E.real(), r_plot, /*step=*/2.0);}

    // Probsability at z, rho plane (log10|u|^2)
    if (modpsi){ plot_z_rho(psi, theta, dr, E.real(), r_plot, true);}

    return 0;
}
