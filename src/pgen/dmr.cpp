//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file dmr.cpp
//! \brief Problem generator for double Mach reflection test.
//!
//! REFERENCE:  Vevek 2019: https://dr.ntu.edu.sg/bitstream/10356/81953/1/On%20alternative%20setups%20of%20the%20double%20Mach%20reflection%20problem.pdf
//========================================================================================

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <cmath>

#include "parameter_input.hpp"
#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "coordinates/cell_locations.hpp"


// ----------------------------------------------------------------------------------------
// ! \fn DMRBoundaryConditions
// ! \brief Sets boundary conditions for double Mach reflection test
// !   - X1 min: fixed post-shock state
// !   - X2 min: if x < x0 : fixed post-shock, else reflecting (v_y = -v_y)
// !   - X2 max: time-dependent (shock moving upward)
// !   - X1 max: outflow (done in input files)
// ----------------------------------------------------------------------------------------
// void DMRBoundaryConditions(Mesh *pm) {
  
//   MeshBlockPack *pmbp = pm->pmb_pack;
//   if (pmbp->phydro == nullptr) return;
  
//   auto &indcs = pm->mb_indcs;
//   auto &size = pm->pmb_pack->pmb->mb_size;
//   int &ng = indcs.ng;
//   int n1 = indcs.nx1 + 2*ng;
//   int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng) : 1;
//   int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng) : 1;
//   int &is = indcs.is; int &ie = indcs.ie;
//   int &js = indcs.js; int &je = indcs.je;
//   int &ks = indcs.ks; int &ke = indcs.ke;
//   int nmb = pmbp->nmb_thispack;
  
//   auto &u0_ = pmbp->phydro->u0;
//   auto &w0_ = pmbp->phydro->w0;
//   auto &mb_bcs = pm->pmb_pack->pmb->mb_bcs;
  
//   // Physic parameters
//   Real gamma0 = 1.4;
//   Real x0 = 0.16666666;
//   Real alpha = 1.0471975511965976;
//   Real tan_alpha = std::tan(alpha);
//   Real sin_alpha = std::sin(alpha);
//   Real cos_alpha = std::cos(alpha);
  
//   Real post_rho = 8.0;
//   Real post_vel = 8.25;
//   Real post_p = 116.5;
//   Real pre_rho = 1.4;
//   Real pre_p = 1.0;
  
//   Real u_post = post_vel * sin_alpha;
//   Real v_post = -post_vel * cos_alpha;
  
//   Real e_tot_post = 0.5 * (post_rho * post_vel * post_vel) + post_p / (gamma0 - 1.0);
//   Real e_tot_pre = pre_p / (gamma0 - 1.0);  // = 2.5
  
//   Real sim_time = pm->time;
  
//   // ==========================================================================
//   // ConsToPrim
//   // ==========================================================================
  
//   // X1 ghost zones
//   pmbp->phydro->peos->ConsToPrim(u0_, w0_, false, is-ng, is-1, 0, n2-1, 0, n3-1);
//   pmbp->phydro->peos->ConsToPrim(u0_, w0_, false, ie+1, ie+ng, 0, n2-1, 0, n3-1);
  
//   // X2 ghost zones
//   pmbp->phydro->peos->ConsToPrim(u0_, w0_, false, 0, n1-1, js-ng, js-1, 0, n3-1);
//   pmbp->phydro->peos->ConsToPrim(u0_, w0_, false, 0, n1-1, je+1, je+ng, 0, n3-1);
  
// ==========================================================================
//  X1 MIN (left) : post-shock state
// ==========================================================================

//   par_for("dmr_bc_x1min", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, ng-1,
//   KOKKOS_LAMBDA(int m, int k, int j, int i) {
//     if (mb_bcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user) {
//       w0_(m, IDN, k, j, i) = post_rho;
//       w0_(m, IVX, k, j, i) = u_post;
//       w0_(m, IVY, k, j, i) = v_post;
//       w0_(m, IVZ, k, j, i) = 0.0;
//       w0_(m, IPR, k, j, i) = post_p;
//     }
//   });
  
// ==========================================================================
// BORD X2 MAX (upper) : time dependant
// ==========================================================================
  
//   Real xs = x0 + 1.0/tan_alpha + 10.0 * sim_time / sin_alpha;

//   par_for("dmr_bc_x2max", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, ng-1, 0, n1-1,
//   KOKKOS_LAMBDA(int m, int k, int j, int i) {
//     if (mb_bcs.d_view(m, BoundaryFace::outer_x2) == BoundaryFlag::user) {
//       Real &x1min = size.d_view(m).x1min;
//       Real &x1max = size.d_view(m).x1max;
//       Real x1v = CellCenterX(i - is, indcs.nx1, x1min, x1max);

//       Real rho, vx, vy, pr;
//       if (x1v < xs) {
//         rho = post_rho;
//         vx = u_post;
//         vy = v_post;
//         pr = post_p;
//       } else {
//         rho = pre_rho;
//         vx = 0.0;
//         vy = 0.0;
//         pr = pre_p;
//       }
      
//       w0_(m, IDN, k, je + j + 1, i) = rho;
//       w0_(m, IVX, k, je + j + 1, i) = vx;
//       w0_(m, IVY, k, je + j + 1, i) = vy;
//       w0_(m, IVZ, k, je + j + 1, i) = 0.0;
//       w0_(m, IPR, k, je + j + 1, i) = pr;
//     }
//   });
  
  // ==========================================================================
  // BORD X2 MIN (bottom) : post-shock before x0 then reflective
  // ==========================================================================
  

//   par_for("dmr_bc_x2min", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, ng-1, 0, n1-1,
//   KOKKOS_LAMBDA(int m, int k, int j, int i) {
//     if (mb_bcs.d_view(m, BoundaryFace::inner_x2) == BoundaryFlag::user) {
//       Real &x1min = size.d_view(m).x1min;
//       Real &x1max = size.d_view(m).x1max;
//       Real x1v = CellCenterX(i - is, indcs.nx1, x1min, x1max);
      
//       int idx = js - j - 1;
      
//       if (x1v < x0) {
//         // Post-shock 
//         w0_(m, IDN, k, j, i) = post_rho;
//         w0_(m, IVX, k, j, i) = u_post;
//         w0_(m, IVY, k, j, i) = v_post;
//         w0_(m, IVZ, k, j, i) = 0.0;
//         w0_(m, IPR, k, j, i) = post_p;
//       } else {
//         // Reflexion
//         w0_(m, IDN, k, j, i) = 0.0 ;//w0_(m, IDN, k, js, i);
//         w0_(m, IVX, k, j, i) = 0.0 ;// w0_(m, IVX, k, js, i);
//         w0_(m, IVY, k, j, i) = 0.0 ;// -w0_(m, IVY, k, js, i);
//         w0_(m, IVZ, k, j, i) = 0.0 ;// w0_(m, IVZ, k, js, i);
//         w0_(m, IPR, k, j, i) = 0.0 ;//w0_(m, IPR, k, js, i);
//       }
//     }
//   });
  
//   // ==========================================================================
//   // PrimToCons on ghost zones
//   // ==========================================================================
  
//   // X1 ghost zones (left only)
//   pmbp->phydro->peos->PrimToCons(w0_, u0_, is-ng, is-1, 0, n2-1, 0, n3-1);
  
//   // X2 ghost zones
//   pmbp->phydro->peos->PrimToCons(w0_, u0_, 0, n1-1, js-ng, js-1, 0, n3-1);
//   pmbp->phydro->peos->PrimToCons(w0_, u0_, 0, n1-1, je+1, je+ng, 0, n3-1);
// }






// ----------------------------------------------------------------------------------------
// ! \fn DMRBoundaryConditions
// ! \brief Sets boundary conditions for double Mach reflection test
// !   - X1 min: fixed post-shock state
// !   - X2 min: if x < x0 : fixed post-shock, else reflecting (v_y = -v_y)
// !   - X2 max: time-dependent (shock moving upward)
// !   - X1 max: outflow (done in input files)
// ----------------------------------------------------------------------------------------
void DMRBoundaryConditions(Mesh *pm) {
  
  MeshBlockPack *pmbp = pm->pmb_pack;
  if (pmbp->phydro == nullptr) return;
  
  auto &indcs = pm->mb_indcs;
  int &ng = indcs.ng;
  int &is = indcs.is; int &ie = indcs.ie;
  int &js = indcs.js; int &je = indcs.je;
  int &ks = indcs.ks; int &ke = indcs.ke;
    
  int n1 = indcs.nx1 + 2*ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng) : 1;
  int nmb = pmbp->nmb_thispack;
  
  auto &u0_ = pmbp->phydro->u0;
  auto &mb_bcs = pm->pmb_pack->pmb->mb_bcs;
  
  // Physic parameters
  Real gamma0 = 1.4;
  Real x0 = 0.16666666;
  Real alpha = 1.0471975511965976;
  Real tan_alpha = std::tan(alpha);
  Real sin_alpha = std::sin(alpha);
  Real cos_alpha = std::cos(alpha);
  
  Real post_rho = 8.0;
  Real post_vel = 8.25;
  Real post_p = 116.5;
  Real pre_rho = 1.4;
  Real pre_p = 1.0;
  
  Real u_post = post_vel * sin_alpha;
  Real v_post = -post_vel * cos_alpha;
  
  Real e_tot_post = 0.5 * (post_rho * post_vel * post_vel) + post_p / (gamma0 - 1.0);
  Real e_tot_pre = pre_p / (gamma0 - 1.0);
  
  Real sim_time = pm->time;
  
  // ==========================================================================
  //  X1 MIN (left) : post-shock state
  // ==========================================================================

  par_for("dmr_bc_x1min", DevExeSpace(), 0, (nmb-1),0,(n3-1),0,(n2-1),
  KOKKOS_LAMBDA(int m, int k, int j) {
    if (mb_bcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user) {
      for (int i = 0; i < ng; ++i) {
        int idx = is - i - 1;
        
        u0_(m, IDN, k, j, idx) = post_rho;
        u0_(m, IM1, k, j, idx) = post_rho * u_post;
        u0_(m, IM2, k, j, idx) = post_rho * v_post;
        u0_(m, IM3, k, j, idx) = 0.0;
        u0_(m, IEN, k, j, idx) = e_tot_post;
      }
    }
  });
  
  // ==========================================================================
  // BORD X2 MAX (upper) : time dependant
  // ==========================================================================
  
  Real xs = x0 + 1.0/tan_alpha + 10.0 * sim_time / sin_alpha;
  
  par_for("dmr_bc_x2max", DevExeSpace(), 0, (nmb-1),0,(n3-1),0,(n1-1),
  KOKKOS_LAMBDA(int m, int k, int i) {
    if (mb_bcs.d_view(m, BoundaryFace::outer_x2) == BoundaryFlag::user) {
      Real &x1min = pm->pmb_pack->pmb->mb_size.d_view(m).x1min;
      Real &x1max = pm->pmb_pack->pmb->mb_size.d_view(m).x1max;
      int nx1 = pm->mb_indcs.nx1;
      Real x_center = CellCenterX(i - is, nx1, x1min, x1max);
      
      Real rho, mx, my, en;
      if (x_center < xs) {
        rho = post_rho;
        mx = post_rho * u_post;
        my = post_rho * v_post;
        en = e_tot_post;
      } else {
        rho = pre_rho;
        mx = 0.0;
        my = 0.0;
        en = e_tot_pre;
      }
      
      for (int j = 0; j < ng; ++j) {
        int idx = je + j + 1;
        
        u0_(m, IDN, k, idx, i) = rho;
        u0_(m, IM1, k, idx, i) = mx;
        u0_(m, IM2, k, idx, i) = my;
        u0_(m, IM3, k, idx, i) = 0.0;
        u0_(m, IEN, k, idx, i) = en;
      }
    }
  });
  
  // ==========================================================================
  // BORD X2 MIN (bottom) : post-shock before x0 then reflective
  // ==========================================================================
  
  par_for("dmr_bc_x2min", DevExeSpace(), 0, (nmb-1),0,(n3-1),0,(n1-1),
  KOKKOS_LAMBDA(int m, int k, int i) {
    if (mb_bcs.d_view(m, BoundaryFace::inner_x2) == BoundaryFlag::user) {
      Real &x1min = pm->pmb_pack->pmb->mb_size.d_view(m).x1min;
      Real &x1max = pm->pmb_pack->pmb->mb_size.d_view(m).x1max;
      int nx1 = pm->mb_indcs.nx1;
      Real x_center = CellCenterX(i - is, nx1, x1min, x1max);
      
      for (int j = 0; j < ng; ++j) {
        int idx = js - j - 1;
        
        if (x_center < x0) {
          // Post-shock 
          u0_(m, IDN, k, idx, i) = post_rho;
          u0_(m, IM1, k, idx, i) = post_rho * u_post;
          u0_(m, IM2, k, idx, i) = post_rho * v_post;
          u0_(m, IM3, k, idx, i) = 0.0;
          u0_(m, IEN, k, idx, i) = e_tot_post;
        } else {
          // Reflexion
          u0_(m, IDN, k, idx, i) = u0_(m, IDN, k, js, i);
          u0_(m, IM1, k, idx, i) = u0_(m, IM1, k, js, i);
          u0_(m, IM2, k, idx, i) = -u0_(m, IM2, k, js, i);
          u0_(m, IM3, k, idx, i) = u0_(m, IM3, k, js, i);
          u0_(m, IEN, k, idx, i) = u0_(m, IEN, k, js, i);
        }
      }
    }
  });
}
void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  if (restart) return;

  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;

  // Check-up 2D
  if (pmbp->pmesh->mb_indcs.nx3 > 1) {
    std::stringstream msg;
    msg << "FATAL ERROR: nx3=" << pmbp->pmesh->mb_indcs.nx3 
        << " but DMR test only works for 2D";
    throw std::runtime_error(msg.str());
  }

  // Physical parameters
  Real gamma0 = 1.4;
  Real x0     = 0.16666666;
  Real alpha  = 1.0471975511965976;
  Real tan_alpha = std::tan(alpha);

  // Post-shock init
  Real post_rho = 8.0;
  Real post_vel = 8.25;
  Real post_p   = 116.5;

  // Pre-shock init
  Real pre_rho  = 1.4;
  Real pre_vel  = 0.0;
  Real pre_p    = 1.0;

  // Velocities
  Real u_post = post_vel * std::sin(alpha);
  Real v_post = -post_vel * std::cos(alpha);
  Real u_pre  = pre_vel * std::sin(alpha);
  Real v_pre  = -pre_vel * std::cos(alpha);

  // Total energy 
  Real e_tot_post = 0.5 * (post_rho * post_vel * post_vel) + post_p / (gamma0 - 1.0);
  Real e_tot_pre  = 0.5 * (pre_rho * pre_vel * pre_vel) + pre_p / (gamma0 - 1.0);

  // Index 
  auto &indcs = pmbp->pmesh->mb_indcs;
  auto &size = pmbp->pmb->mb_size;
  int &is = indcs.is; int &ie = indcs.ie;
  int &js = indcs.js; int &je = indcs.je;
  int &ks = indcs.ks; int &ke = indcs.ke;

  auto &u0_ = pmbp->phydro->u0;

  par_for("pgen_dmr", DevExeSpace(), 0, (pmbp->nmb_thispack-1), ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    Real &x1min = size.d_view(m).x1min;
    Real &x1max = size.d_view(m).x1max;
    int nx1 = indcs.nx1;
    Real x1v = CellCenterX(i-is, nx1, x1min, x1max);

    Real &x2min = size.d_view(m).x2min;
    Real &x2max = size.d_view(m).x2max;
    int nx2 = indcs.nx2;
    Real x2v = CellCenterX(j-js, nx2, x2min, x2max);

    Real &x3min = size.d_view(m).x3min;
    Real &x3max = size.d_view(m).x3max;
    int nx3 = indcs.nx3;
    Real x3v = CellCenterX(k-ks, nx3, x3min, x3max);

    Real x_shock = x0 + x2v / tan_alpha;

    if (x1v < x_shock) {
      u0_(m, IDN, k, j, i) = post_rho;
      u0_(m, IM1, k, j, i) = post_rho * u_post;
      u0_(m, IM2, k, j, i) = post_rho * v_post;
      u0_(m, IM3, k, j, i) = 0.0;
      u0_(m, IEN, k, j, i) = e_tot_post;
    } else {
      u0_(m, IDN, k, j, i) = pre_rho;
      u0_(m, IM1, k, j, i) = pre_rho * u_pre;
      u0_(m, IM2, k, j, i) = pre_rho * v_pre;
      u0_(m, IM3, k, j, i) = 0.0;
      u0_(m, IEN, k, j, i) = e_tot_pre;
    }
  });

    user_bcs_func = DMRBoundaryConditions;
}