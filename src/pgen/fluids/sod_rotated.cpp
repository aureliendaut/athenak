//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sod_rotated.cpp
//! \brief Problem generator for a rotated Sod shock tube test.
//!
//! Inspired by Dyablo's AnalyticalFormula_sod with angle support.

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
//! \fn ProblemGenerator::SodRotated()
//! \brief Problem generator for the rotated Sod shock tube test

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
              << std::endl << "SodRotated requires <hydro> block" << std::endl;
    exit(EXIT_FAILURE);
  }

  auto &eos = pmbp->phydro->peos->eos_data;

  // Parse left state
  HydPrim1D wl;
  wl.d  = pin->GetReal("problem", "dl");
  wl.vx = pin->GetOrAddReal("problem", "ul", 0.0);
  wl.vy = pin->GetOrAddReal("problem", "vl", 0.0);
  wl.vz = 0.0;
  wl.e  = pin->GetReal("problem", "pl") / (eos.gamma - 1.0);

  // Parse right state
  HydPrim1D wr;
  wr.d  = pin->GetReal("problem", "dr");
  wr.vx = pin->GetOrAddReal("problem", "ur", 0.0);
  wr.vy = pin->GetOrAddReal("problem", "vr", 0.0);
  wr.vz = 0.0;
  wr.e  = pin->GetReal("problem", "pr") / (eos.gamma - 1.0);

  // Read angle (radians). Default = 0 -> classic Sod along x1
  Real theta = pin->GetOrAddReal("problem", "theta", 0.0);
  Real cos_t = std::cos(theta);
  Real sin_t = std::sin(theta);

  auto &w0 = pmbp->phydro->w0;

  par_for("pgen_sod_rotated", DevExeSpace(),
          0, (pmbp->nmb_thispack-1), ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    Real &x1min = size.d_view(m).x1min;
    Real &x1max = size.d_view(m).x1max;
    Real &x2min = size.d_view(m).x2min;
    Real &x2max = size.d_view(m).x2max;

    Real x = CellCenterX(i-is, indcs.nx1, x1min, x1max);
    Real y = CellCenterX(j-js, indcs.nx2, x2min, x2max);

    Real side = (x - 0.5)*cos_t + (y - 0.5)*sin_t;

    if (side < 0.0) {
      w0(m,IDN,k,j,i) = wl.d;
      w0(m,IVX,k,j,i) = wl.vx;
      w0(m,IVY,k,j,i) = wl.vy;
      w0(m,IVZ,k,j,i) = wl.vz;
      w0(m,IEN,k,j,i) = wl.e;
    } else {
      w0(m,IDN,k,j,i) = wr.d;
      w0(m,IVX,k,j,i) = wr.vx;
      w0(m,IVY,k,j,i) = wr.vy;
      w0(m,IVZ,k,j,i) = wr.vz;
      w0(m,IEN,k,j,i) = wr.e;
    }
  });

  // Convert primitives to conserved
  auto &u0 = pmbp->phydro->u0;
  pmbp->phydro->peos->PrimToCons(w0, u0, is, ie, js, je, ks, ke);

  return;
}
