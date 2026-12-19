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

#ifndef QTIE_PLOTTER_H
#define QTIE_PLOTTER_H

#include <Eigen/Dense>

bool plot_wave3d(const Eigen::MatrixXcd& psi,
                 double dr,
                 double dtheta,
                 double E_MeV,
                 double limit = 15.0,
                 double step = 0.75);

bool plot_z_rho(const Eigen::MatrixXcd& psi,
                const Eigen::VectorXd& theta,
                double dr,
                double E_MeV,
                double r_max = 15.0,
                bool use_log = true);

#endif // QTIE_PLOTTER_H
