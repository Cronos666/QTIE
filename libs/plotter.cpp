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
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

using Eigen::Index;
using Eigen::MatrixXd;
using Eigen::MatrixXcd;
using Eigen::VectorXd;

namespace {

struct TempScript {
    std::string path;
    FILE* fp = nullptr;

    TempScript() = default;
    TempScript(const TempScript&) = delete;
    TempScript& operator=(const TempScript&) = delete;

    ~TempScript() {
        if (fp) {
            std::fclose(fp);
        }
        if (!path.empty()) {
            std::remove(path.c_str());
        }
    }
};

bool open_temp_script(TempScript& script) {
    const char* tmpdir = std::getenv("TMPDIR");
    std::string pattern = (tmpdir && tmpdir[0] != '\0') ? std::string(tmpdir) : "/tmp";
    if (pattern.back() != '/') {
        pattern += '/';
    }
    pattern += "qtie_gp_XXXXXX";

    std::vector<char> tmpl(pattern.begin(), pattern.end());
    tmpl.push_back('\0');

    int fd = mkstemp(tmpl.data());
    if (fd < 0) {
        std::cerr << "Failed to create temporary gnuplot script.\n";
        return false;
    }

    script.path.assign(tmpl.data());
    script.fp = fdopen(fd, "w");
    if (!script.fp) {
        close(fd);
        std::cerr << "Failed to open temporary gnuplot script for writing.\n";
        return false;
    }
    return true;
}

bool run_gnuplot_script(TempScript& script) {
    if (!script.fp) {
        return false;
    }

    const bool write_ok = (std::fflush(script.fp) == 0) && (std::ferror(script.fp) == 0);
    const int close_rc = std::fclose(script.fp);
    script.fp = nullptr;

    if (!write_ok || close_rc != 0) {
        std::cerr << "Failed to finish writing temporary gnuplot script.\n";
        return false;
    }

    pid_t pid = fork();
    if (pid < 0) {
        std::cerr << "Failed to fork gnuplot process.\n";
        return false;
    }
    if (pid == 0) {
        char prog[] = "gnuplot";
        execlp(prog, prog, script.path.c_str(), static_cast<char*>(nullptr));
        _exit(127);
    }

    int status = 0;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) {
            std::cerr << "Failed waiting for gnuplot process.\n";
            return false;
        }
    }

    if (WIFEXITED(status)) {
        int code = WEXITSTATUS(status);
        if (code == 127) {
            std::cerr << "Warning: gnuplot exited with code 127 (exec failed or gnuplot not in PATH).\n";
            return false;
        }
        if (code != 0) {
            std::cerr << "Warning: gnuplot exited with code " << code << "\n";
            return false;
        }
        return true;
    }
    if (WIFSIGNALED(status)) {
        std::cerr << "Warning: gnuplot terminated by signal " << WTERMSIG(status) << "\n";
        return false;
    }
    std::cerr << "Warning: gnuplot exited with status " << status << "\n";
    return false;
}

} // namespace

bool plot_wave3d(const MatrixXcd& psi,
                 double dr,
                 double dtheta,
                 double E_MeV,
                 double limit,
                 double step) {
    if (psi.rows() < 2 || psi.cols() < 2 || dr <= 0.0 || dtheta <= 0.0 || limit <= 0.0) {
        std::cerr << "Invalid input parameters for plot_wave3d.\n";
        return false;
    }

    // Cap grid density so gnuplot stays under ~100k points
    const double min_step = limit / 30.0;
    if (step <= 0.0 || step < min_step) {
        step = min_step;
    }

    TempScript script;
    if (!open_temp_script(script)) {
        return false;
    }
    FILE* gp = script.fp;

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
        "set xyplane at 0\n"
        "splot $wave3d using 1:2:3:4 with points pt 7 ps 0.85 palette notitle\n"
        "pause mouse close\n",
        E_MeV
    );

    return run_gnuplot_script(script);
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

    const Index angles  = psi.rows();
    const Index steps   = psi.cols();
    const Index idx_max = std::min(steps - 1, static_cast<Index>(std::llround(r_max / dr)));
    if (idx_max < 1) {
        std::cerr << "Invalid radial range for plot_z_rho.\n";
        return false;
    }

    TempScript script;
    if (!open_temp_script(script)) {
        return false;
    }
    FILE* gp = script.fp;

    const Index r_stride = std::max<Index>(1, idx_max / 150);
    const Index a_stride = 2;
    MatrixXd psi2 = psi.leftCols(idx_max + 1).cwiseAbs2();
    const double psi2_max  = psi2.maxCoeff();
    const double log_floor = (psi2_max > 0.0) ? std::max(psi2_max * 1e-50, 1e-300) : 1e-300;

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

    return run_gnuplot_script(script);
}
