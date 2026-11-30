//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone (IAS) and the Athena development team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file TRML_driven.cpp
//! \brief Driven hydro with an optional cold layer and temperature-controlled z faces.

#include <cmath>
#include <iostream>

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "globals.hpp"
#include "hydro/hydro.hpp"
#include "parameter_input.hpp"
#include "pgen.hpp"
#include "trml_utils.hpp"

namespace {
Real temperature_hot;
Real reservoir_pressure;
bool reflect_normal_velocity;

void ThermalZBoundaries(Mesh *pm) {
  auto *pack = pm->pmb_pack;
  const auto &in = pm->mb_indcs;
  const auto u = pack->phydro->u0;
  const auto flags = pack->pmb->mb_bcs.d_view;
  const int nvar = pack->phydro->nhydro + pack->phydro->nscalars;
  const Real gm1 = pack->phydro->peos->eos_data.gamma - 1.0;
  const bool reflect = reflect_normal_velocity;
  const int ng = in.ng;

  for (int side = 0; side < 2; ++side) {
    const auto face = side == 0 ? BoundaryFace::inner_x3 : BoundaryFace::outer_x3;
    const int edge = side == 0 ? in.ks : in.ke;
    const int inward = side == 0 ? 1 : -1;
    const Real temperature = side == 0 ? trml::trml_cooling.temperature_cold : temperature_hot;
    par_for("trml_thermal_z", DevExeSpace(), 0, pack->nmb_thispack-1,
            0, in.nx2+2*ng-1, 0, in.nx1+2*ng-1,
            KOKKOS_LAMBDA(int m, int j, int i) {
      if (flags(m, face) != BoundaryFlag::user) return;
      const Real density = u(m, IDN, edge, j, i);
      const Real kinetic = 0.5*(SQR(u(m, IM1, edge, j, i)) + SQR(u(m, IM2, edge, j, i)) +
                                 SQR(u(m, IM3, edge, j, i)))/density;
      // Set the active edge temperature before copying or reflecting the full state.
      u(m, IEN, edge, j, i) = density*temperature/gm1 + kinetic;
      for (int g = 0; g < ng; ++g) {
        const int source = edge + (reflect ? inward*g : 0);
        const int ghost = edge - inward*(g+1);
        for (int n = 0; n < nvar; ++n) u(m, n, ghost, j, i) = u(m, n, source, j, i);
        if (reflect) u(m, IM3, ghost, j, i) *= -1.0;
      }
    });
  }
}

void PeriodicVelocityReservoirs(Mesh *pm) {
  auto *pack = pm->pmb_pack;
  const auto &in = pm->mb_indcs;
  const auto u = pack->phydro->u0;
  const auto flags = pack->pmb->mb_bcs.d_view;
  const int scalar = pack->phydro->nhydro;
  const Real eint = reservoir_pressure/(pack->phydro->peos->eos_data.gamma - 1.0);
  const int ng = in.ng;

  for (int side = 0; side < 2; ++side) {
    const bool bottom = side == 0;
    const auto face = bottom ? BoundaryFace::inner_x3 : BoundaryFace::outer_x3;
    const int edge = bottom ? in.ks : in.ke;
    const int outward = bottom ? -1 : 1;
    const Real temperature = bottom ? trml::trml_cooling.temperature_cold : temperature_hot;
    const Real density = reservoir_pressure/temperature;
    par_for("trml_periodic_velocity_reservoir", DevExeSpace(), 0, pack->nmb_thispack-1,
            0, ng-1, 0, in.nx2+2*ng-1, 0, in.nx1+2*ng-1,
            KOKKOS_LAMBDA(int m, int g, int j, int i) {
      if (flags(m, face) != BoundaryFlag::periodic) return;
      const int k = edge + outward*(g+1);
      // Retain the velocities from the opposite face's periodic halo exchange.
      const Real ratio = density/u(m, IDN, k, j, i);
      u(m, IDN, k, j, i) = density;
      u(m, IM1, k, j, i) *= ratio;
      u(m, IM2, k, j, i) *= ratio;
      u(m, IM3, k, j, i) *= ratio;
      u(m, IEN, k, j, i) = eint + 0.5*(SQR(u(m, IM1, k, j, i)) +
                                       SQR(u(m, IM2, k, j, i)) +
                                       SQR(u(m, IM3, k, j, i)))/density;
      u(m, scalar, k, j, i) = bottom ? density : 0.0;
    });
  }
}

void HotTopReservoir(Mesh *pm) {
  auto *pack = pm->pmb_pack;
  const auto &in = pm->mb_indcs;
  const auto u = pack->phydro->u0;
  const auto flags = pack->pmb->mb_bcs.d_view;
  const int scalar = pack->phydro->nhydro;
  const Real density = reservoir_pressure/temperature_hot;
  const Real eint = reservoir_pressure/(pack->phydro->peos->eos_data.gamma - 1.0);
  const int ng = in.ng;
  const int ke = in.ke;
  par_for("trml_hot_top_reservoir", DevExeSpace(), 0, pack->nmb_thispack-1,
          0, in.nx2+2*ng-1, 0, in.nx1+2*ng-1,
          KOKKOS_LAMBDA(int m, int j, int i) {
    if (flags(m, BoundaryFace::outer_x3) != BoundaryFlag::user) return;
    const Real ratio = density/u(m, IDN, ke, j, i);
    const Real mx = ratio*u(m, IM1, ke, j, i);
    const Real my = ratio*u(m, IM2, ke, j, i);
    // The Riemann solver sets the normal flux against a stationary hot reservoir.
    const Real energy = eint + 0.5*(SQR(mx) + SQR(my))/density;
    for (int g = 1; g <= ng; ++g) {
      const int k = ke + g;
      u(m, IDN, k, j, i) = density;
      u(m, IM1, k, j, i) = mx;
      u(m, IM2, k, j, i) = my;
      u(m, IM3, k, j, i) = 0.0;
      u(m, IEN, k, j, i) = energy;
      u(m, scalar, k, j, i) = 0.0;
    }
  });
}

void InsertBottomLayer(Mesh *pm, Real thickness, bool preserve_momentum) {
  auto *pack = pm->pmb_pack;
  const auto in = pm->mb_indcs;
  const auto u = pack->phydro->u0;
  const auto size = pack->pmb->mb_size.d_view;
  const int scalar = pack->phydro->nhydro;
  const Real gm1 = pack->phydro->peos->eos_data.gamma - 1.0;
  const Real cold = trml::trml_cooling.temperature_cold;
  const Real lower_z = pm->mesh_size.x3min;
  const Real lz = pm->mesh_size.x3max - lower_z;
  const Real dz = lz/pm->mesh_indcs.nx3;
  if (!std::isfinite(thickness) || thickness < 2*dz || thickness + dz >= lz) {
    trml::TRMLInputError("bottom layer must span at least two cells and fit below the top wall");
  }
  par_for("trml_insert_bottom_layer", DevExeSpace(), 0, pack->nmb_thispack-1,
          in.ks, in.ke, in.js, in.je, in.is, in.ie,
          KOKKOS_LAMBDA(int m, int k, int j, int i) {
    const auto &block = size(m);
    const Real z = CellCenterX(k-in.ks, in.nx3, block.x3min, block.x3max);
    const Real s = fmin(1.0, fmax(0.0, (thickness + dz - (z-lower_z))/(2*dz)));
    if (s > 0.0) {
      trml::InsertColdMaterial(u, m, k, j, i, scalar, gm1, cold, s*s*(3-2*s),
                              preserve_momentum);
    }
  });
}
}  // namespace

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  auto *pm = pmy_mesh_;
  auto *pack = pm->pmb_pack;
  auto *hydro = pack->phydro;
  const auto &coord = *pack->pcoord;
  if (!pm->three_d || pm->multilevel || hydro == nullptr || pack->pmhd != nullptr ||
      !hydro->peos->eos_data.is_ideal || hydro->nscalars != 1 || pack->pturb == nullptr ||
      coord.is_special_relativistic || coord.is_general_relativistic ||
      coord.is_dynamical_relativistic) {
    trml::TRMLInputError("TRML_driven requires uniform 3D ideal Newtonian hydro with "
                         "turbulence driving and one passive scalar");
  }
  const auto &bc = pm->mesh_bcs;
  if (bc[BoundaryFace::inner_x1] != BoundaryFlag::periodic ||
      bc[BoundaryFace::outer_x1] != BoundaryFlag::periodic ||
      bc[BoundaryFace::inner_x2] != BoundaryFlag::periodic ||
      bc[BoundaryFace::outer_x2] != BoundaryFlag::periodic) {
    trml::TRMLInputError("TRML_driven requires periodic x and y faces");
  }

  const bool periodic_z = bc[BoundaryFace::inner_x3] == BoundaryFlag::periodic &&
                          bc[BoundaryFace::outer_x3] == BoundaryFlag::periodic;
  const bool thermal_z = bc[BoundaryFace::inner_x3] == BoundaryFlag::user &&
                         bc[BoundaryFace::outer_x3] == BoundaryFlag::user;
  const bool hot_top = bc[BoundaryFace::inner_x3] == BoundaryFlag::reflect &&
                       bc[BoundaryFace::outer_x3] == BoundaryFlag::user;
  const bool periodic_velocity =
      pin->GetOrAddBoolean("problem", "periodic_velocity_reservoirs", false);
  if (periodic_velocity && !periodic_z) {
    trml::TRMLInputError("periodic velocity reservoirs require two periodic z faces");
  }
  if (thermal_z || periodic_velocity || hot_top) {
    if (!restart || !pin->GetBoolean("cooling", "enabled") ||
        pin->GetString("cooling", "cooling_model") != "user") {
      trml::TRMLInputError("thermal z boundaries require a restart with TRML cooling enabled");
    }
    trml::ConfigureCooling(this, pin, pack);
    temperature_hot = pin->GetReal("problem", "trml_temperature_hot");
    if (!std::isfinite(temperature_hot) || temperature_hot <= trml::trml_cooling.cutoff) {
      trml::TRMLInputError("hot wall temperature must be above the cooling cutoff");
    }
    if (periodic_velocity || hot_top) {
      reservoir_pressure = pin->GetReal("problem", "trml_reservoir_pressure");
      if (!std::isfinite(reservoir_pressure) || reservoir_pressure <= 0.0) {
        trml::TRMLInputError("reservoir pressure must be finite and positive");
      }
    }
    if (periodic_velocity) {
      user_bcs = true;
      user_bcs_func = PeriodicVelocityReservoirs;
    } else if (hot_top) {
      user_bcs_func = HotTopReservoir;
    } else {
      reflect_normal_velocity = pin->GetOrAddBoolean("problem", "reflect_normal_velocity", true);
      user_bcs_func = ThermalZBoundaries;
    }
    if (!pin->GetOrAddBoolean("problem", "trml_bottom_layer_inserted", false)) {
      const bool preserve_momentum =
          pin->GetOrAddBoolean("problem", "trml_seed_preserve_momentum", true);
      InsertBottomLayer(pm, pin->GetReal("problem", "trml_layer_thickness"), preserve_momentum);
      pin->SetBoolean("problem", "trml_bottom_layer_inserted", true);
      if (global_variable::my_rank == 0) {
        std::cout << "Inserted TRML bottom layer at t=" << pm->time << std::endl;
      }
    }
    return;
  }

  if (!periodic_z && (bc[BoundaryFace::inner_x3] != BoundaryFlag::reflect ||
                      bc[BoundaryFace::outer_x3] != BoundaryFlag::reflect)) {
    trml::TRMLInputError("use two reflecting or periodic z faces for spin-up");
  }
  if (restart) return;

  const auto in = pm->mb_indcs;
  const auto u = hydro->u0;
  const int scalar = hydro->nhydro;
  const Real density = pin->GetOrAddReal("problem", "d_n", 1.0);
  const Real gamma = hydro->peos->eos_data.gamma;
  const Real eint = 1.0/(gamma*(gamma - 1.0));
  par_for("trml_driven_hot_ic", DevExeSpace(), 0, pack->nmb_thispack-1,
          in.ks, in.ke, in.js, in.je, in.is, in.ie,
          KOKKOS_LAMBDA(int m, int k, int j, int i) {
    u(m, IDN, k, j, i) = density;
    u(m, IM1, k, j, i) = 0.0;
    u(m, IM2, k, j, i) = 0.0;
    u(m, IM3, k, j, i) = 0.0;
    u(m, IEN, k, j, i) = eint;
    u(m, scalar, k, j, i) = 0.0;
  });
}
