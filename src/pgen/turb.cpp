//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file turb.cpp
//  \brief Problem generator for turbulence
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream> // cout

#include "athena.hpp"
#include "parameter_input.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "srcterms/cooling.hpp"
#include "pgen.hpp"


// User-defined history functions
void TurbulentHistory(HistoryData *pdata, Mesh *pm);

namespace {
struct TRMLCoolingData {
  Real temperature_cold, cutoff, t_cool_min, beta;
};

TRMLCoolingData trml_cooling;

[[noreturn]] void TRMLInputError(const char *message) {
  std::cerr << "### FATAL ERROR in turb TRML setup: " << message << std::endl;
  std::exit(EXIT_FAILURE);
}

void TRMLCooling(MeshBlockPack *pack, const DvceArray5D<Real> &w0, const EOS_Data &eos,
                 const cooling::RuntimeData &, Real bdt, Real history_bdt,
                 DvceArray5D<Real> &u0, Real &gross_energy, Real &net_energy) {
  if (bdt == 0.0) return;
  const auto &in = pack->pmesh->mb_indcs;
  const auto size = pack->pmb->mb_size.d_view;
  const auto data = trml_cooling;
  const Real gm1 = eos.gamma - 1.0;
  const Real step = bdt/data.t_cool_min;
  const Real reference_temperature = data.beta > 0.0 ? data.temperature_cold : data.cutoff;
  const auto policy = Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<4>>(
      {0, in.ks, in.js, in.is}, {pack->nmb_thispack, in.ke+1, in.je+1, in.ie+1});
  Real removed;
  Kokkos::parallel_reduce("turb_trml_cooling", policy,
      KOKKOS_LAMBDA(int m, int k, int j, int i, Real &sum) {
        const Real rho = w0(m, IDN, k, j, i);
        const Real eint = w0(m, IEN, k, j, i);
        const Real temperature = gm1*eint/rho;
        if (temperature <= data.temperature_cold || temperature > data.cutoff) return;

        // Analytic fixed-density update from simple_TRML, with a cold floor.
        Real next_eint;
        if (data.beta == 0.0) {
          next_eint = eint*exp(-step);
        } else {
          const Real factor = 1.0 - data.beta*step*
                                    pow(temperature/reference_temperature, -data.beta);
          next_eint = factor > 0.0 ? eint*pow(factor, 1.0/data.beta) : 0.0;
        }
        const Real loss = eint - fmax(next_eint, rho*data.temperature_cold/gm1);
        u0(m, IEN, k, j, i) -= loss;
        const auto &block = size(m);
        sum += loss*block.dx1*block.dx2*block.dx3;
      }, Kokkos::Sum<Real>(removed));
  gross_energy = net_energy = removed*(history_bdt/bdt);
}

void TRMLCoolingTimestep(MeshBlockPack *, const DvceArray5D<Real> &, const EOS_Data &,
                         const cooling::RuntimeData &, const cooling::TimestepData &data,
                         Real &dtnew) {
  dtnew = std::min(dtnew, data.factor*trml_cooling.t_cool_min);
}

void InsertTRMLSlab(Mesh *pm, Real half_width, Real temperature_cold) {
  auto *pack = pm->pmb_pack;
  auto *hydro = pack->phydro;
  if (!pm->three_d || !pm->strictly_periodic || pm->multilevel || hydro->nscalars != 1) {
    TRMLInputError("slab insertion requires a uniform 3D periodic mesh with one scalar");
  }
  const auto &box = pm->mesh_size;
  const Real center = 0.5*(box.x3min + box.x3max);
  const Real half_box = 0.5*(box.x3max - box.x3min);
  const Real dx3 = 2.0*half_box/pm->mesh_indcs.nx3;
  if (half_width < dx3 || half_width + dx3 >= half_box) {
    TRMLInputError("slab half-width must span at least one cell and fit inside the box");
  }
  const auto in = pm->mb_indcs;
  const auto size = pack->pmb->mb_size.d_view;
  const auto u = hydro->u0;
  const int scalar = hydro->nhydro;
  const Real gm1 = hydro->peos->eos_data.gamma - 1.0;
  par_for("turb_insert_trml_slab", DevExeSpace(), 0, pack->nmb_thispack-1,
          in.ks, in.ke, in.js, in.je, in.is, in.ie,
          KOKKOS_LAMBDA(int m, int k, int j, int i) {
    const auto &block = size(m);
    const Real z = CellCenterX(k-in.ks, in.nx3, block.x3min, block.x3max);
    const Real s = fmin(1.0, fmax(0.0, (half_width + dx3 - fabs(z-center))/(2.0*dx3)));
    if (s == 0.0) return;
    const Real weight = s*s*(3.0 - 2.0*s);
    const Real rho = u(m, IDN, k, j, i);
    const Real kinetic = 0.5*(SQR(u(m, IM1, k, j, i)) + SQR(u(m, IM2, k, j, i)) +
                              SQR(u(m, IM3, k, j, i)))/rho;
    const Real eint = u(m, IEN, k, j, i) - kinetic;
    const Real seed = weight*gm1*eint/temperature_cold;
    const Real density = (1.0-weight)*rho + seed;
    const Real ratio = density/rho;
    // Preserve pressure and each velocity component while replacing the gas.
    u(m, IDN, k, j, i) = density;
    u(m, IM1, k, j, i) *= ratio;
    u(m, IM2, k, j, i) *= ratio;
    u(m, IM3, k, j, i) *= ratio;
    u(m, IEN, k, j, i) = eint + kinetic*ratio;
    u(m, scalar, k, j, i) = seed;
  });
}
}  // namespace


//----------------------------------------------------------------------------------------
//! \fn void MeshBlock::Turb_()
//  \brief Problem Generator for turbulence

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;
  auto &indcs = pmy_mesh_->mb_indcs;

  if (pin->DoesParameterExist("problem", "trml_t_cool_min")) {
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
    user_cooling_func = TRMLCooling;
    user_cooling_timestep_func = TRMLCoolingTimestep;

    if (pin->DoesParameterExist("problem", "trml_slab_half_width")) {
      const Real width = pin->GetReal("problem", "trml_slab_half_width");
      if (!std::isfinite(width) || width < 0.0 || (width > 0.0 && !restart)) {
        TRMLInputError("a positive slab half-width can only be provided on restart");
      }
      if (width > 0.0 && !pin->GetOrAddBoolean("problem", "trml_slab_inserted", false)) {
        InsertTRMLSlab(pmy_mesh_, width, cold);
        pin->SetBoolean("problem", "trml_slab_inserted", true);
        if (global_variable::my_rank == 0) {
          std::cout << "Inserted TRML slab at t=" << pmy_mesh_->time << std::endl;
        }
      }
    }
  }
  if (restart) return;

  if (pmbp->phydro == nullptr && pmbp->pmhd == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
       << "Turbulence problem generator can only be run with Hydro and/or MHD, but no "
       << "<hydro> or <mhd> block in input file" << std::endl;
    exit(EXIT_FAILURE);
  }

  // enroll user history function
  user_hist_func = TurbulentHistory;

  // capture variables for kernel
  int &is = indcs.is; int &ie = indcs.ie;
  int &js = indcs.js; int &je = indcs.je;
  int &ks = indcs.ks; int &ke = indcs.ke;

  Real cs = 1.0;
  if (pmbp->phydro != nullptr) {
    cs = pin->GetOrAddReal("hydro","iso_sound_speed",1.0);
  } else if (pmbp->pmhd != nullptr) {
    cs = pin->GetOrAddReal("mhd","iso_sound_speed",1.0);
  }

  Real beta = pin->GetOrAddReal("problem","beta",1.0);

  // Initialize Hydro variables -------------------------------
  if (pmbp->phydro != nullptr) {
    Real d_i = pin->GetOrAddReal("problem","d_i",1.0);
    Real d_n = pin->GetOrAddReal("problem","d_n",1.0);
    auto &u0 = pmbp->phydro->u0;
    EOS_Data &eos = pmbp->phydro->peos->eos_data;
    const int nhydro = pmbp->phydro->nhydro, nscalars = pmbp->phydro->nscalars;
    Real gm1 = eos.gamma - 1.0;
    Real p0 = 1.0/eos.gamma;

    // Set initial conditions
    par_for("pgen_turb", DevExeSpace(),0,(pmbp->nmb_thispack-1),ks,ke,js,je,is,ie,
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      u0(m,IDN,k,j,i) = d_n;
      u0(m,IM1,k,j,i) = 0.0;
      u0(m,IM2,k,j,i) = 0.0;
      u0(m,IM3,k,j,i) = 0.0;
      if (eos.is_ideal) {
        u0(m,IEN,k,j,i) = p0/gm1 +
           0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i)) +
           SQR(u0(m,IM3,k,j,i)))/u0(m,IDN,k,j,i);
      }
      for (int n = nhydro; n < nhydro+nscalars; ++n) u0(m,n,k,j,i) = 0.0;
    });
  }

  // Initialize MHD variables ---------------------------------
  if (pmbp->pmhd != nullptr) {
    Real d_i = pin->GetOrAddReal("problem","d_i",1.0);
    Real d_n = pin->GetOrAddReal("problem","d_n",1.0);
    int ifield = pin->GetOrAddInteger("problem","ifield",2);
    if (ifield != 1 && ifield != 2) {
      std::cout << "### FATAL ERROR in " << __FILE__
                << " at line " << __LINE__ << std::endl
                << "Invalid <problem>/ifield = " << ifield
                << ", allowed values are 1 (zero-net-flux Bz) or 2 (uniform Bz)."
                << std::endl;
      exit(EXIT_FAILURE);
    }
    Real B0 = cs*std::sqrt(2.0*d_i/beta);
    Real x1size = pmy_mesh_->mesh_size.x1max - pmy_mesh_->mesh_size.x1min;
    Real kx = 2.0*(M_PI/x1size);
    auto &u0 = pmbp->pmhd->u0;
    auto &b0 = pmbp->pmhd->b0;
    auto &size = pmbp->pmb->mb_size;
    EOS_Data &eos = pmbp->pmhd->peos->eos_data;
    Real gm1 = 0.0;
    Real p0 = 0.0;
    if (eos.is_ideal) {
      gm1 = eos.gamma - 1.0;
      p0 = d_i*SQR(cs)/eos.gamma;
      B0 = std::sqrt(2.0*p0/beta);
    }

    // Set initial conditions
    par_for("pgen_turb", DevExeSpace(),0,(pmbp->nmb_thispack-1),ks,ke,js,je,is,ie,
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      u0(m,IDN,k,j,i) = d_i;
      u0(m,IM1,k,j,i) = 0.0;
      u0(m,IM2,k,j,i) = 0.0;
      u0(m,IM3,k,j,i) = 0.0;

      Real &x1min = size.d_view(m).x1min;
      Real &x1max = size.d_view(m).x1max;
      int nx1 = indcs.nx1;
      Real x1v = CellCenterX(i-is, nx1, x1min, x1max);

      const Real bz = (ifield == 1) ? B0*std::sin(kx*x1v) : B0;
      b0.x1f(m,k,j,i) = 0.0;
      b0.x2f(m,k,j,i) = 0.0;
      b0.x3f(m,k,j,i) = bz;
      if (i==ie) {b0.x1f(m,k,j,i+1) = 0.0;}
      if (j==je) {b0.x2f(m,k,j+1,i) = 0.0;}
      if (k==ke) {b0.x3f(m,k+1,j,i) = bz;}

      if (eos.is_ideal) {
        // Bz is independent of z; avoid reading a face another thread initializes.
        u0(m,IEN,k,j,i) = p0/gm1 + 0.5*bz*bz +
           0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i)) +
           SQR(u0(m,IM3,k,j,i)))/u0(m,IDN,k,j,i);
      }
    });
  }

  // Initialize ion-neutral variables -------------------------
  if (pmbp->pionn != nullptr) {
    Real d_i = pin->GetOrAddReal("problem","d_i",1.0);
    Real d_n = pin->GetOrAddReal("problem","d_n",1.0);
    int ifield = pin->GetOrAddInteger("problem","ifield",2);
    if (ifield != 1 && ifield != 2) {
      std::cout << "### FATAL ERROR in " << __FILE__
                << " at line " << __LINE__ << std::endl
                << "Invalid <problem>/ifield = " << ifield
                << ", allowed values are 1 (zero-net-flux Bz) or 2 (uniform Bz)."
                << std::endl;
      exit(EXIT_FAILURE);
    }
    Real B0 = cs*std::sqrt(2.0*(d_i+d_n)/beta);
    Real x1size = pmy_mesh_->mesh_size.x1max - pmy_mesh_->mesh_size.x1min;
    Real kx = 2.0*(M_PI/x1size);

    // MHD
    auto &u0 = pmbp->pmhd->u0;
    auto &b0 = pmbp->pmhd->b0;
    auto &size = pmbp->pmb->mb_size;
    EOS_Data &eos = pmbp->pmhd->peos->eos_data;
    Real gm1 = eos.gamma - 1.0;
    Real p0 = d_i/eos.gamma; // TODO(@user): multiply by ionized density

    // Set initial conditions
    par_for("pgen_turb_mhd", DevExeSpace(),0,(pmbp->nmb_thispack-1),ks,ke,js,je,is,ie,
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      u0(m,IDN,k,j,i) = d_i;
      u0(m,IM1,k,j,i) = 0.0;
      u0(m,IM2,k,j,i) = 0.0;
      u0(m,IM3,k,j,i) = 0.0;

      Real &x1min = size.d_view(m).x1min;
      Real &x1max = size.d_view(m).x1max;
      int nx1 = indcs.nx1;
      Real x1v = CellCenterX(i-is, nx1, x1min, x1max);

      const Real bz = (ifield == 1) ? B0*std::sin(kx*x1v) : B0;
      b0.x1f(m,k,j,i) = 0.0;
      b0.x2f(m,k,j,i) = 0.0;
      b0.x3f(m,k,j,i) = bz;
      if (i==ie) {b0.x1f(m,k,j,i+1) = 0.0;}
      if (j==je) {b0.x2f(m,k,j+1,i) = 0.0;}
      if (k==ke) {b0.x3f(m,k+1,j,i) = bz;}

      if (eos.is_ideal) {
        // Bz is independent of z; avoid reading a face another thread initializes.
        u0(m,IEN,k,j,i) = p0/gm1 + 0.5*bz*bz +
           0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i)) +
           SQR(u0(m,IM3,k,j,i)))/u0(m,IDN,k,j,i);
      }
    });
    // Hydro
    auto &u0_ = pmbp->phydro->u0;
    EOS_Data &eos_ = pmbp->phydro->peos->eos_data;
    Real gm1_ = eos_.gamma - 1.0;
    Real p0_ = d_n/eos_.gamma; // TODO(@user): multiply by neutral density

    // Set initial conditions
    par_for("pgen_turb_hydro", DevExeSpace(),0,(pmbp->nmb_thispack-1),ks,ke,js,je,is,ie,
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      u0_(m,IDN,k,j,i) = d_n;
      u0_(m,IM1,k,j,i) = 0.0;
      u0_(m,IM2,k,j,i) = 0.0;
      u0_(m,IM3,k,j,i) = 0.0;
      if (eos_.is_ideal) {
        u0_(m,IEN,k,j,i) = p0_/gm1_ +
            0.5*(SQR(u0_(m,IM1,k,j,i)) + SQR(u0_(m,IM2,k,j,i)) +
            SQR(u0_(m,IM3,k,j,i)))/u0_(m,IDN,k,j,i);
      }
    });
  }

  return;
}


//----------------------------------------------------------------------------------------
// Function for computing history variables
// 0 = < B^4 >
// 1 = < (d_j B_i)(d_j B_i) >
// 2 = < (B_j d_j B_i)(B_k d_k B_i) >
// 3 = < |BxJ|^2 >
// 4 = < |B.J|^2 >
// 5 = < U^2 >
// 6 = < (d_j U_i)(d_j U_i) >
void TurbulentHistory(HistoryData *pdata, Mesh *pm) {
  pdata->nhist = 11;
  pdata->label[0] = "Bx";
  pdata->label[1] = "By";
  pdata->label[2] = "Bz";
  pdata->label[3] = "B^2";
  pdata->label[4] = "B^4";
  pdata->label[5] = "dB^2";
  pdata->label[6] = "BdB^2";
  pdata->label[7] = "|BxJ|^2";
  pdata->label[8] = "|B.J|^2";
  pdata->label[9] = "U^2";
  pdata->label[10] = "dU";

  // capture class variabels for kernel
  auto &bcc = pm->pmb_pack->pmhd->bcc0;
  auto &b = pm->pmb_pack->pmhd->b0;
  auto &w0_ = pm->pmb_pack->pmhd->w0;
  auto &size = pm->pmb_pack->pmb->mb_size;
  int &nhist_ = pdata->nhist;

  // loop over all MeshBlocks in this pack
  auto &indcs = pm->pmb_pack->pmesh->mb_indcs;
  int is = indcs.is; int nx1 = indcs.nx1;
  int js = indcs.js; int nx2 = indcs.nx2;
  int ks = indcs.ks; int nx3 = indcs.nx3;
  const int nmkji = (pm->pmb_pack->nmb_thispack)*nx3*nx2*nx1;
  const int nkji = nx3*nx2*nx1;
  const int nji  = nx2*nx1;
  array_sum::GlobalSum sum_this_mb;
  Kokkos::parallel_reduce("HistSums",Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
  KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &mb_sum) {
    // compute n,k,j,i indices of thread
    int m = (idx)/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = (idx - m*nkji - k*nji - j*nx1) + is;
    k += ks;
    j += js;

    Real vol = size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
    Real dx_squared = size.d_view(m).dx1 * size.d_view(m).dx1;

    // MHD conserved variables:
    array_sum::GlobalSum hvars;

    // calculate mean B
    hvars.the_array[0] = bcc(m,IBX,k,j,i);
    hvars.the_array[1] = bcc(m,IBY,k,j,i);
    hvars.the_array[2] = bcc(m,IBZ,k,j,i);

    // 0 = < B^2 >
    Real B_mag_sq = bcc(m,IBX,k,j,i)*bcc(m,IBX,k,j,i)
                  + bcc(m,IBY,k,j,i)*bcc(m,IBY,k,j,i)
                  + bcc(m,IBZ,k,j,i)*bcc(m,IBZ,k,j,i);
    hvars.the_array[3] = B_mag_sq*vol;
    // 0 = < B^4 >
    Real B_fourth = B_mag_sq*B_mag_sq;
    hvars.the_array[4] = B_fourth*vol;
    // 1 = < (d_j B_i)(d_j B_i) >
    hvars.the_array[5] = (
      ((b.x1f(m,k,j,i+1)-b.x1f(m,k,j,i))*(b.x1f(m,k,j,i+1)-b.x1f(m,k,j,i))
     + (b.x2f(m,k,j+1,i)-b.x2f(m,k,j,i))*(b.x2f(m,k,j+1,i)-b.x2f(m,k,j,i))
     + (b.x3f(m,k+1,j,i)-b.x3f(m,k,j,i))*(b.x3f(m,k+1,j,i)-b.x3f(m,k,j,i))
     + 0.25*(bcc(m,IBX,k,j+1,i)-bcc(m,IBX,k,j-1,i))
           *(bcc(m,IBX,k,j+1,i)-bcc(m,IBX,k,j-1,i))
     + 0.25*(bcc(m,IBX,k+1,j,i)-bcc(m,IBX,k-1,j,i))
           *(bcc(m,IBX,k+1,j,i)-bcc(m,IBX,k-1,j,i))
     + 0.25*(bcc(m,IBY,k,j,i+1)-bcc(m,IBY,k,j,i-1))
           *(bcc(m,IBY,k,j,i+1)-bcc(m,IBY,k,j,i-1))
     + 0.25*(bcc(m,IBY,k+1,j,i)-bcc(m,IBY,k-1,j,i))
           *(bcc(m,IBY,k+1,j,i)-bcc(m,IBY,k-1,j,i))
     + 0.25*(bcc(m,IBZ,k,j,i+1)-bcc(m,IBZ,k,j,i-1))
           *(bcc(m,IBZ,k,j,i+1)-bcc(m,IBZ,k,j,i-1))
     + 0.25*(bcc(m,IBZ,k,j+1,i)-bcc(m,IBZ,k,j-1,i))
           *(bcc(m,IBZ,k,j+1,i)-bcc(m,IBZ,k,j-1,i)))
       / dx_squared)*vol;
    // 2 = < (B_j d_j B_i)(B_k d_k B_i) >
    Real bdb1 = bcc(m,IBX,k,j,i)*(b.x1f(m,k,j,i+1)-b.x1f(m,k,j,i))
                +0.5*bcc(m,IBY,k,j,i)*(bcc(m,IBX,k,j+1,i)-bcc(m,IBX,k,j-1,i))
                +0.5*bcc(m,IBZ,k,j,i)*(bcc(m,IBX,k+1,j,i)-bcc(m,IBX,k-1,j,i));
    Real bdb2 = bcc(m,IBY,k,j,i)*(b.x2f(m,k,j+1,i)-b.x2f(m,k,j,i))
                +0.5*bcc(m,IBZ,k,j,i)*(bcc(m,IBY,k+1,j,i)-bcc(m,IBY,k-1,j,i))
                +0.5*bcc(m,IBX,k,j,i)*(bcc(m,IBY,k,j,i+1)-bcc(m,IBY,k,j,i-1));
    Real bdb3 = bcc(m,IBZ,k,j,i)*(b.x3f(m,k+1,j,i)-b.x3f(m,k,j,i))
                +0.5*bcc(m,IBX,k,j,i)*(bcc(m,IBZ,k,j,i+1)-bcc(m,IBZ,k,j,i-1))
                +0.5*bcc(m,IBY,k,j,i)*(bcc(m,IBZ,k,j+1,i)-bcc(m,IBZ,k,j-1,i));
    hvars.the_array[6] = ((bdb1*bdb1 + bdb2*bdb2 + bdb3*bdb3) / dx_squared)*vol;
    // 3 = < |BxJ|^2 >
    Real Jx = 0.5*(bcc(m,IBZ,k,j+1,i)-bcc(m,IBZ,k,j-1,i))
             -0.5*(bcc(m,IBY,k+1,j,i)-bcc(m,IBY,k-1,j,i));
    Real Jy = 0.5*(bcc(m,IBX,k+1,j,i)-bcc(m,IBX,k-1,j,i))
             -0.5*(bcc(m,IBZ,k,j,i+1)-bcc(m,IBZ,k,j,i-1));
    Real Jz = 0.5*(bcc(m,IBY,k,j,i+1)-bcc(m,IBY,k,j,i-1))
             -0.5*(bcc(m,IBX,k,j+1,i)-bcc(m,IBX,k,j-1,i));
    hvars.the_array[7] =((
       (bcc(m,IBY,k,j,i)*Jz - bcc(m,IBZ,k,j,i)*Jy)
      *(bcc(m,IBY,k,j,i)*Jz - bcc(m,IBZ,k,j,i)*Jy)
      +(bcc(m,IBZ,k,j,i)*Jx - bcc(m,IBX,k,j,i)*Jz)
      *(bcc(m,IBZ,k,j,i)*Jx - bcc(m,IBX,k,j,i)*Jz)
      +(bcc(m,IBX,k,j,i)*Jy - bcc(m,IBY,k,j,i)*Jx)
      *(bcc(m,IBX,k,j,i)*Jy - bcc(m,IBY,k,j,i)*Jx))
                    / dx_squared)*vol;
    // 4 = < |B.J|^2 >
    hvars.the_array[8] = (
      ((bcc(m,IBX,k,j,i)*Jx + bcc(m,IBY,k,j,i)*Jy + bcc(m,IBZ,k,j,i)*Jz)
      *(bcc(m,IBX,k,j,i)*Jx + bcc(m,IBY,k,j,i)*Jy + bcc(m,IBZ,k,j,i)*Jz)
                          )/dx_squared)*vol;
    // 5 = < U^2 >
    hvars.the_array[9] += ((w0_(m,IVX,k,j,i)*w0_(m,IVX,k,j,i))
                        + (w0_(m,IVY,k,j,i)*w0_(m,IVY,k,j,i))
                        + (w0_(m,IVZ,k,j,i)*w0_(m,IVZ,k,j,i)))*vol;
    // 6 = < (d_j U_i)(d_j U_i) >
    hvars.the_array[10] +=
    (((0.25*(w0_(m,IVX,k,j,i+1)-w0_(m,IVX,k,j,i-1))
           *(w0_(m,IVX,k,j,i+1)-w0_(m,IVX,k,j,i-1))
     + 0.25*(w0_(m,IVY,k,j+1,i)-w0_(m,IVY,k,j-1,i))
           *(w0_(m,IVY,k,j+1,i)-w0_(m,IVY,k,j-1,i))
     + 0.25*(w0_(m,IVZ,k+1,j,i)-w0_(m,IVZ,k-1,j,i))
           *(w0_(m,IVZ,k+1,j,i)-w0_(m,IVZ,k-1,j,i))
     + 0.25*(w0_(m,IVX,k,j+1,i)-w0_(m,IVX,k,j-1,i))
           *(w0_(m,IVX,k,j+1,i)-w0_(m,IVX,k,j-1,i))
     + 0.25*(w0_(m,IVX,k+1,j,i)-w0_(m,IVX,k-1,j,i))
           *(w0_(m,IVX,k+1,j,i)-w0_(m,IVX,k-1,j,i))
     + 0.25*(w0_(m,IVY,k,j,i+1)-w0_(m,IVY,k,j,i-1))
           *(w0_(m,IVY,k,j,i+1)-w0_(m,IVY,k,j,i-1))
     + 0.25*(w0_(m,IVY,k+1,j,i)-w0_(m,IVY,k-1,j,i))
           *(w0_(m,IVY,k+1,j,i)-w0_(m,IVY,k-1,j,i))
     + 0.25*(w0_(m,IVZ,k,j,i+1)-w0_(m,IVZ,k,j,i-1))
           *(w0_(m,IVZ,k,j,i+1)-w0_(m,IVZ,k,j,i-1))
     + 0.25*(w0_(m,IVZ,k,j+1,i)-w0_(m,IVZ,k,j-1,i))
           *(w0_(m,IVZ,k,j+1,i)-w0_(m,IVZ,k,j-1,i))))
     / dx_squared)*vol;

    // fill rest of the_array with zeros, if nhist < NHISTORY_VARIABLES
    for (int n=nhist_; n<NHISTORY_VARIABLES; ++n) {
      hvars.the_array[n] = 0.0;
    }

    // sum into parallel reduce
    mb_sum += hvars;
  }, Kokkos::Sum<array_sum::GlobalSum>(sum_this_mb));
  Kokkos::fence();

  // store data into hdata array
  for (int n=0; n<pdata->nhist; ++n) {
    pdata->hdata[n] = sum_this_mb.the_array[n];
  }
  return;
}
