#ifndef PGEN_TRML_UTILS_HPP_
#define PGEN_TRML_UTILS_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "parameter_input.hpp"
#include "pgen.hpp"
#include "srcterms/cooling.hpp"

namespace trml {
struct TRMLCoolingData {
  Real temperature_cold, cutoff, t_cool_min, beta;
};

inline TRMLCoolingData trml_cooling;

[[noreturn]] inline void TRMLInputError(const char *message) {
  std::cerr << "### FATAL ERROR in turb TRML setup: " << message << std::endl;
  std::exit(EXIT_FAILURE);
}

KOKKOS_INLINE_FUNCTION
Real CooledQuantity(Real quantity, Real temperature, Real floor, Real bdt,
                    const TRMLCoolingData &data) {
  if (temperature <= data.temperature_cold || temperature > data.cutoff) return quantity;

  // Analytic fixed-density update from simple_TRML, with a cold floor.
  const Real step = bdt/data.t_cool_min;
  Real next;
  if (data.beta == 0.0) {
    next = quantity*exp(-step);
  } else {
    const Real reference = data.beta > 0.0 ? data.temperature_cold : data.cutoff;
    const Real factor = 1.0 - data.beta*step*pow(temperature/reference, -data.beta);
    next = factor > 0.0 ? quantity*pow(factor, 1.0/data.beta) : 0.0;
  }
  return fmax(next, floor);
}

KOKKOS_INLINE_FUNCTION
Real CooledInternalEnergy(Real eint, Real rho, Real gm1, Real bdt,
                          const TRMLCoolingData &data) {
  return CooledQuantity(eint, gm1*eint/rho, rho*data.temperature_cold/gm1, bdt, data);
}

inline void TRMLCooling(MeshBlockPack *pack, const DvceArray5D<Real> &w0, const EOS_Data &eos,
                        const cooling::RuntimeData &, Real bdt, Real history_bdt,
                        DvceArray5D<Real> &u0, Real &gross_energy, Real &net_energy) {
  if (bdt == 0.0) return;
  const auto &in = pack->pmesh->mb_indcs;
  const auto size = pack->pmb->mb_size.d_view;
  const auto data = trml_cooling;
  const Real gm1 = eos.gamma - 1.0;
  const auto policy = Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<4>>(
      {0, in.ks, in.js, in.is}, {pack->nmb_thispack, in.ke+1, in.je+1, in.ie+1});
  Real removed;
  Kokkos::parallel_reduce("turb_trml_cooling", policy,
      KOKKOS_LAMBDA(int m, int k, int j, int i, Real &sum) {
        const Real rho = w0(m, IDN, k, j, i);
        const Real eint = w0(m, IEN, k, j, i);
        const Real loss = eint - CooledInternalEnergy(eint, rho, gm1, bdt, data);
        if (loss == 0.0) return;
        u0(m, IEN, k, j, i) -= loss;
        const auto &block = size(m);
        sum += loss*block.dx1*block.dx2*block.dx3;
      }, Kokkos::Sum<Real>(removed));
  gross_energy = net_energy = removed*(history_bdt/bdt);
}

inline void TRMLCoolingTimestep(MeshBlockPack *, const DvceArray5D<Real> &, const EOS_Data &,
                                const cooling::RuntimeData &,
                                const cooling::TimestepData &data, Real &dtnew) {
  dtnew = std::min(dtnew, data.factor*trml_cooling.t_cool_min);
}

inline void ConfigureCooling(ProblemGenerator *pgen, ParameterInput *pin,
                             MeshBlockPack *pmbp) {
  auto *hydro = pmbp->phydro;
  if (hydro == nullptr || pmbp->pmhd != nullptr || !hydro->peos->eos_data.is_ideal) {
    TRMLInputError("TRML cooling requires ideal hydro");
  }
  const Real cold = pin->GetReal("problem", "trml_temperature_cold");
  const Real cutoff = cold*pin->GetOrAddReal("problem", "trml_cutoff_over_cold", 20.0);
  const Real t_cool_min = pin->GetReal("problem", "trml_t_cool_min");
  const Real beta = pin->GetOrAddReal("problem", "trml_beta", 0.0);
  if (!std::isfinite(cold) || !std::isfinite(cutoff) || !std::isfinite(t_cool_min) ||
      !std::isfinite(beta) || cold <= 0.0 || cold < hydro->peos->eos_data.tfloor ||
      cutoff <= cold || t_cool_min <= 0.0) {
    TRMLInputError("invalid cold temperature, cooling cutoff, cooling time, or beta");
  }
  trml_cooling = {cold, cutoff, t_cool_min, beta};
  pgen->user_cooling_func = TRMLCooling;
  pgen->user_cooling_timestep_func = TRMLCoolingTimestep;
}

KOKKOS_INLINE_FUNCTION
void InsertColdMaterial(const DvceArray5D<Real> &u, int m, int k, int j, int i,
                        int scalar, Real gm1, Real temperature_cold, Real weight,
                        bool preserve_momentum = false) {
  const Real rho = u(m, IDN, k, j, i);
  const Real kinetic = 0.5*(SQR(u(m, IM1, k, j, i)) + SQR(u(m, IM2, k, j, i)) +
                            SQR(u(m, IM3, k, j, i)))/rho;
  const Real eint = u(m, IEN, k, j, i) - kinetic;
  const Real seed = weight*gm1*eint/temperature_cold;
  const Real density = (1.0-weight)*rho + seed;
  const Real ratio = density/rho;
  u(m, IDN, k, j, i) = density;
  if (!preserve_momentum) {
    u(m, IM1, k, j, i) *= ratio;
    u(m, IM2, k, j, i) *= ratio;
    u(m, IM3, k, j, i) *= ratio;
  }
  // Preserve thermal pressure using the kinetic energy of the seeded state.
  u(m, IEN, k, j, i) = eint + (preserve_momentum ? kinetic/ratio : kinetic*ratio);
  u(m, scalar, k, j, i) = seed;
}
}  // namespace trml

#endif  // PGEN_TRML_UTILS_HPP_
