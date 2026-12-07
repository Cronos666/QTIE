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

using namespace Eigen;

struct PotConst{
  double e;
  double hdash;
  double eps0;
  double Z1,Z2;
  double beta2,beta4;
  double Rd0,Ralfa;
  double a;
  double v0;
  double l;
}
PotConst Vtot;
Vtot.e=1.602176620899e-19;
Vtot.hdash=1.05457180013e-34;
Vtot.Z1 = 92;
Vtot.Z2 = 2;
Vtot.beta2 = 0.215;
Vtot.beta4 = 0.093;
Vtot.Rd0 = 7.41e-15;
Vtot.a = 0.55e-15;
Vtot.v0 = 150*Vtot.e*1e6;
Vtot.l = 0;
Vtot.eps0=8.854187817e-12;
Vtot.Ralfa=1.9e-15;

double potential(PotConst Vcon, double theta){

  double y20;
  double y40;

  double R=Vcon.Rd0*(1+Vcon.beta2*y20+ Vcon.beta4*y40)+Vcon.Ralfa;

  //R=R(θ), y20=y20(θ), y40=y40(θ)
  double Vc= Vcon.Z1*Vcon.Z2*Vcon.e*Vcon.e/(4*M_PI*Vcon.eps0);
  if (r<=R){
    Vc*= (1/2*R)*(3 - r*r/(R*R));
  }else{
    double s=1+3*Vcon.Rd0*Vcon.Rd0*Vcon.beta2*.y20/(5*r*r);
    s+=pow( (Vcon.Rd0/r),4)*Vcon.beta4*y40/3;
    Vc*=s/r;
  }

  double Vw= -v0/(1+ exp((r-R)/a);

  double Vcfg = hdash*hdash*l*(l+1)/(2*mu*r*r) 
  //trzeba dodać meow
  return sum;
}



int main (int argc, char *argv[]) {
  std::cout<<"---------------------------------------\n";
  std::cout<<" Quantum Time-dependent Isotope Engine\n";
  std::cout<<"---------------------------------------\n";
  return 0;
}
