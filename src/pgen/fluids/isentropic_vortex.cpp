//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file isentropic_vortex.cpp
//! \brief Problem generator for the 2D isentropic vortex advected in a periodic box.
//!
//! Same initial condition, parameters and defaults as Dyablo's isentropic_vortex
//! (AnalyticalFormula_isentropic_vortex): "Shu" row of Table 1 of Spiegel, Huynh &
//! DeBonis, AIAA 2015-2444. The vortex starts at (0, 0), values are taken at cell centers.

#include <cmath>
#include <iostream>

#include "athena.hpp"
#include "parameter_input.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "pgen/pgen.hpp"

//----------------------------------------------------------------------------------------
//! \fn ProblemGenerator::UserProblem()
//! \brief Problem generator for the isentropic vortex test

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  if (restart) return;

  // capture variables for the kernel
  auto &indcs = pmy_mesh_->mb_indcs;
  int &is = indcs.is; int &ie = indcs.ie;
  int &js = indcs.js; int &je = indcs.je;
  int &ks = indcs.ks; int &ke = indcs.ke;
  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;
  auto &size = pmbp->pmb->mb_size;

  if (pmbp->phydro == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "IsentropicVortex requires <hydro> block" << std::endl;
    exit(EXIT_FAILURE);
  }

  auto &eos = pmbp->phydro->peos->eos_data;
  Real gamma = eos.gamma;
  Real gm1 = gamma - 1.0;

  // Same parameters and defaults as Dyablo's isentropic_vortex initial condition
  Real alpha = pin->GetOrAddReal("problem", "alpha_deg", 45.0) * M_PI / 180.0;
  Real mach  = pin->GetOrAddReal("problem", "Mach", std::sqrt(2.0/gamma));
  Real r     = pin->GetOrAddReal("problem", "R", 1.0);
  Real sigma = pin->GetOrAddReal("problem", "sigma", 1.0);
  Real beta  = pin->GetOrAddReal("problem", "beta",
                                 mach*5.0*std::sqrt(2.0)/(4.0*M_PI)*std::exp(0.5));

  auto &w0 = pmbp->phydro->w0;

  par_for("pgen_isentropic_vortex", DevExeSpace(),
          0, (pmbp->nmb_thispack-1), ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    Real &x1min = size.d_view(m).x1min;
    Real &x1max = size.d_view(m).x1max;
    Real &x2min = size.d_view(m).x2min;
    Real &x2max = size.d_view(m).x2max;

    Real x = CellCenterX(i-is, indcs.nx1, x1min, x1max);
    Real y = CellCenterX(j-js, indcs.nx2, x2min, x2max);

    // Perturbation strength (eq 21)
    Real f = -1.0/(2.0*sigma*sigma) * (x*x + y*y)/(r*r);

    // Gaussian (eq 20)
    Real omega = beta*exp(f);

    // Initial perturbations (eq 22)
    Real du = -y/r*omega;
    Real dv =  x/r*omega;
    Real dT = -0.5*gm1*omega*omega;

    // Primitive values (eq 23)
    Real rho = pow(1.0 + dT, 1.0/gm1);
    Real u   = mach*cos(alpha) + du;
    Real v   = mach*sin(alpha) + dv;
    Real p   = pow(1.0 + dT, gamma/gm1)/gamma;

    w0(m,IDN,k,j,i) = rho;
    w0(m,IVX,k,j,i) = u;
    w0(m,IVY,k,j,i) = v;
    w0(m,IVZ,k,j,i) = 0.0;
    w0(m,IEN,k,j,i) = p/gm1;   // internal energy, as in sod_rotated.cpp
  });

  // Convert primitives to conserved
  auto &u0 = pmbp->phydro->u0;
  pmbp->phydro->peos->PrimToCons(w0, u0, is, ie, js, je, ks, ke);

  return;
}
