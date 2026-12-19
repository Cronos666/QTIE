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

#include "plotter.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

using Eigen::Index;
using Eigen::MatrixXd;
using Eigen::MatrixXcd;
using Eigen::VectorXd;

bool plot_wave3d(const MatrixXcd& psi,
                 double dr,
                 double dtheta,
                 double E_MeV,
                 double limit,
                 double step) {
    FILE* gp = popen("gnuplot", "w");
    if (!gp) {
        std::cerr << "Failed to open gnuplot pipe.\n";
        return false;
    }

    const Index angles = psi.rows();
    const Index steps  = psi.cols();
    MatrixXd psi2 = psi.cwiseAbs2();

    std::fprintf(gp, "$wave3d << EOD\n");
    for (double x = -limit; x <= limit; x += step) {
        for (double y = -limit; y <= limit; y += step) {
            for (double z = -limit; z <= limit; z += step) {
                double r = std::sqrt(x * x + y * y + z * z);
                if (r > limit || r < 1e-6) continue;

                // Cut away the front octant so interior nodes are visible
                if (x > 0.0 && y < 0.0 && z > 0.0) continue;

                double cos_t = z / r;
                if (cos_t > 1.0) cos_t = 1.0;
                if (cos_t < -1.0) cos_t = -1.0;
                double theta_3d = std::acos(cos_t);

                Index i = static_cast<Index>(std::llround(r / dr));
                Index j = static_cast<Index>(std::llround(theta_3d / dtheta));
                if (i < 0 || j < 0 || i >= steps || j >= angles) continue;

                // Linear |psi|^2; swap to std::log10(psi2(j, i) + 1e-300) to see faint nodes/tail
                double val = psi2(j, i);
                std::fprintf(gp, "%.3f %.3f %.3f %.6e\n", x, y, z, val);
            }
        }
    }
    std::fprintf(gp, "EOD\n");

    std::fprintf(gp,
        "set terminal x11 size 1000,800 enhanced font 'Sans,11'\n"
        "set title 'Alpha Probability Density |psi(x, y, z)|^2 at E = %.2f MeV'\n"
        "set xlabel 'x [fm]'\n"
        "set ylabel 'y [fm]'\n"
        "set zlabel 'z [fm]'\n"
        "set cblabel '|psi|^2 [fm^-3]'\n"
        "set format cb '%%.1e'\n"
        "set view equal xyz\n"
        "set palette rgbformulae 33,13,10\n"
        "set ticslevel 0\n"
        "splot $wave3d using 1:2:3:4 with points pt 7 ps 0.85 palette notitle\n"
        "pause mouse close\n",
        E_MeV
    );

    std::fflush(gp);
    int gp_status = pclose(gp);
    if (gp_status != 0) {
        std::cerr << "Warning: gnuplot exited with status " << gp_status << "\n";
        return false;
    }

    return true;
}

bool plot_z_rho(const MatrixXcd& psi,
                const VectorXd& theta,
                double dr,
                double E_MeV,
                double r_max,
                bool use_log) {
    if (psi.rows() < 2 || psi.cols() < 2 || theta.size() != psi.rows() ||
        dr <= 0.0 || r_max <= 0.0) {
        std::cerr << "Invalid input parameters for plot_z_rho.\n";
        return false;
    }

    FILE* gp = popen("gnuplot", "w");
    if (!gp) {
        std::cerr << "Failed to open gnuplot pipe.\n";
        return false;
    }

    const Index angles   = psi.rows();
    const Index steps    = psi.cols();
    const Index idx_max  = std::min(steps - 1, static_cast<Index>(std::llround(r_max / dr)));
    if (idx_max < 1) {
        std::cerr << "Invalid radial range for plot_z_rho.\n";
        pclose(gp);
        return false;
    }

    const Index r_stride = std::max<Index>(1, idx_max / 150);
    const Index a_stride = 2;
    MatrixXd psi2 = psi.leftCols(idx_max + 1).cwiseAbs2();
    const double psi2_max  = psi2.maxCoeff();
    const double log_floor = (psi2_max > 0.0) ? psi2_max * 1e-200 : 1e-300;

    auto emit_row = [&](Index j) {
        double c = std::cos(theta(j));
        double s = std::sin(theta(j));
        Index last_i = 0;
        for (Index i = 0; i <= idx_max; i += r_stride) {
            double r   = i * dr;
            double z   = r * c;
            double rho = r * s;
            double val = use_log ? std::log10(std::max(psi2(j, i), log_floor)) : psi2(j, i);
            std::fprintf(gp, "%.4f %.4f %.6e\n", z, rho, val);
            last_i = i;
        }
        if (last_i != idx_max) {
            double r   = idx_max * dr;
            double z   = r * c;
            double rho = r * s;
            double val = use_log ? std::log10(std::max(psi2(j, idx_max), log_floor)) : psi2(j, idx_max);
            std::fprintf(gp, "%.4f %.4f %.6e\n", z, rho, val);
        }
        std::fprintf(gp, "\n");
    };

    std::fprintf(gp, "$zrho << EOD\n");
    for (Index j = 0; j < angles; j += a_stride) {
        emit_row(j);
    }
    // Explicitly close the 0 / 2*pi seam if stride skips the last angle
    if ((angles - 1) % a_stride != 0) {
        emit_row(angles - 1);
    }
    std::fprintf(gp, "EOD\n");

    const char* title_qty = use_log ? "log_{10}|psi(z, rho)|^2" : "|psi(z, rho)|^2";
    const char* val_label = use_log ? "log_{10}|psi|^2" : "|psi|^2 [fm^-3]";
    const char* cb_fmt    = use_log ? "%.1f" : "%.1e";

    std::fprintf(gp,
        "set terminal x11 size 1000,800 enhanced font 'Sans,11'\n"
        "set title 'Alpha Probability Density %s at E = %.2f MeV'\n"
        "set xlabel 'z [fm]'\n"
        "set ylabel 'rho [fm]'\n"
        "set zlabel '%s'\n"
        "set cblabel '%s'\n"
        "set format cb '%s'\n"
        "set view equal xy\n"
        "set pm3d at s\n"
        "set palette rgbformulae 33,13,10\n"
        "splot $zrho using 1:2:3 with pm3d notitle\n"
        "pause mouse close\n",
        title_qty,
        E_MeV,
        val_label,
        val_label,
        cb_fmt
    );

    std::fflush(gp);
    int gp_status = pclose(gp);
    if (gp_status != 0) {
        std::cerr << "Warning: gnuplot exited with status " << gp_status << "\n";
        return false;
    }

    return true;
}
