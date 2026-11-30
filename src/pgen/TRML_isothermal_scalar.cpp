//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone (IAS) and the Athena development team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file TRML_isothermal_scalar.cpp
//! \brief Driven isothermal gas with advected, cooling scalars.

#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "globals.hpp"
#include "hydro/hydro.hpp"
#include "parameter_input.hpp"
#include "pgen.hpp"
#include "trml_utils.hpp"

namespace {
std::vector<trml::TRMLCoolingData> scalar_curves;

void CoolScalar(Mesh *pm, Real dt) {
  if (dt <= 0.0) return;
  auto *pack = pm->pmb_pack;
  const auto &in = pm->mb_indcs;
  const auto u = pack->phydro->u0;
  const int first = pack->phydro->nhydro;
  const Real dfloor = pack->phydro->peos->eos_data.dfloor;
  for (int n = 0; n < static_cast<int>(scalar_curves.size()); ++n) {
    const auto curve = scalar_curves[n];
    const int scalar = first+n;
    par_for("trml_cool_scalar", DevExeSpace(), 0, pack->nmb_thispack-1,
            in.ks, in.ke, in.js, in.je, in.is, in.ie,
            KOKKOS_LAMBDA(int m, int k, int j, int i) {
      const Real rho = fmax(u(m, IDN, k, j, i), dfloor);
      Real &rho_scalar = u(m, scalar, k, j, i);
      // Cool the scalar after advection so newly mixed cells can enter the window.
      const Real value = rho_scalar/rho;
      if (value >= curve.cutoff) return;
      rho_scalar = trml::CooledQuantity(rho_scalar, value,
                                       rho*curve.temperature_cold, dt, curve);
    });
  }
}
}  // namespace

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  auto *pm = pmy_mesh_;
  auto *pack = pm->pmb_pack;
  auto *hydro = pack->phydro;
  const auto &bc = pm->mesh_bcs;
  if (!pm->three_d || pm->multilevel || hydro == nullptr || pack->pmhd != nullptr ||
      hydro->peos->eos_data.is_ideal || hydro->nscalars < 1 || pack->pturb == nullptr ||
      bc[BoundaryFace::inner_x1] != BoundaryFlag::periodic ||
      bc[BoundaryFace::outer_x1] != BoundaryFlag::periodic ||
      bc[BoundaryFace::inner_x2] != BoundaryFlag::periodic ||
      bc[BoundaryFace::outer_x2] != BoundaryFlag::periodic ||
      bc[BoundaryFace::inner_x3] != BoundaryFlag::reflect ||
      bc[BoundaryFace::outer_x3] != BoundaryFlag::reflect) {
    trml::TRMLInputError("TRML_isothermal_scalar requires driven uniform 3D isothermal hydro, "
                         "at least one scalar, periodic x/y, and reflecting z faces");
  }

  const bool cool = pin->GetBoolean("problem", "trml_seed_and_cool");
  if (cool && !restart) trml::TRMLInputError("enable trml_seed_and_cool on restart after spin-up");
  if (restart && !cool) return;

  const int count = hydro->nscalars;
  Real cold = 1.0;
  Real seed_top = pm->mesh_size.x3min;
  if (cool) {
    const Real chi = pin->GetReal("problem", "trml_chi");
    const Real cutoff_over_cold = pin->GetReal("problem", "trml_cutoff_over_cold");
    const Real beta = pin->GetReal("problem", "trml_beta");
    const Real thickness = pin->GetReal("problem", "trml_layer_thickness");
    const Real length = pm->mesh_size.x3max - pm->mesh_size.x3min;
    if (!std::isfinite(chi) || chi <= 1.0 || !std::isfinite(cutoff_over_cold) ||
        cutoff_over_cold <= 1.0 || cutoff_over_cold > chi || !std::isfinite(beta) ||
        !std::isfinite(thickness) ||
        thickness < length/pm->mesh_indcs.nx3 || thickness >= length) {
      trml::TRMLInputError("invalid scalar cooling curve or seed layer thickness");
    }
    cold = 1.0/chi;
    seed_top += thickness;
    scalar_curves.assign(count, {cold, cutoff_over_cold/chi, 0.0, beta});
    if (count == 1) {
      scalar_curves.front().t_cool_min = pin->GetReal("problem", "trml_t_cool_min");
    } else {
      std::istringstream times(pin->GetString("problem", "trml_t_cool_min_list"));
      for (auto &curve : scalar_curves) {
        if (!(times >> curve.t_cool_min)) {
          trml::TRMLInputError("trml_t_cool_min_list requires one cooling time per scalar");
        }
      }
      std::string extra;
      if (times >> extra) {
        trml::TRMLInputError("trml_t_cool_min_list requires one cooling time per scalar");
      }
    }
    for (const auto &curve : scalar_curves) {
      if (!std::isfinite(curve.t_cool_min) || curve.t_cool_min <= 0.0) {
        trml::TRMLInputError("scalar cooling times must be finite and positive");
      }
    }
    user_srcs = true;
    user_srcs_func = CoolScalar;
    if (pin->GetOrAddBoolean("problem", "trml_scalar_seeded", false)) return;
  }

  const auto &in = pm->mb_indcs;
  const auto u = hydro->u0;
  const auto size = pack->pmb->mb_size.d_view;
  const int first = hydro->nhydro;
  par_for("trml_initialize_scalar", DevExeSpace(), 0, pack->nmb_thispack-1,
          in.ks, in.ke, in.js, in.je, in.is, in.ie,
          KOKKOS_LAMBDA(int m, int k, int j, int i) {
    if (!restart) {
      u(m, IDN, k, j, i) = 1.0;
      u(m, IM1, k, j, i) = 0.0;
      u(m, IM2, k, j, i) = 0.0;
      u(m, IM3, k, j, i) = 0.0;
    }
    const auto &block = size(m);
    const Real z = CellCenterX(k-in.ks, in.nx3, block.x3min, block.x3max);
    const Real rho_scalar = u(m, IDN, k, j, i)*(z < seed_top ? cold : 1.0);
    for (int n = 0; n < count; ++n) u(m, first+n, k, j, i) = rho_scalar;
  });
  if (cool) {
    pin->SetBoolean("problem", "trml_scalar_seeded", true);
    if (global_variable::my_rank == 0) {
      std::cout << "Seeded cold TRML scalar layer at t=" << pm->time << std::endl;
    }
  }
}
