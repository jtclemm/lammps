/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifndef LMP_KSPACE_GRAV_H
#define LMP_KSPACE_GRAV_H

namespace LAMMPS_NS {

// Turns a Coulomb KSpace solver (Ewald or PPPM) into a solver for
// Newtonian gravity.  The definitions are in kspace_grav.cpp, which
// explicitly instantiates the template for each supported base class.

template <class Base> class KSpaceGrav : public Base {
 public:
  KSpaceGrav(class LAMMPS *);
  ~KSpaceGrav() override;
  void init() override;
  void compute(int, int) override;
  void qsum_qsq(int warning_flag = 1) override;
  void two_charge() override;
  double memory_usage() override;

  // members of the dependent base class used here, with unchanged access

  using Base::g_ewald;
  using Base::two_charge_force;
  using Base::vatom;
  using Base::virial;
  using Base::warn_nocharge;

 protected:
  using Base::atom;
  using Base::comm;
  using Base::error;
  using Base::force;
  using Base::memory;
  using Base::world;

  using Base::q2;
  using Base::qqrd2e;
  using Base::qsqsum;
  using Base::qsum;
  using Base::scale;
  using Base::slabflag;
  using Base::vflag_atom;
  using Base::vflag_global;
  using Base::volume;

  double gconst;       // gravitational constant G, taken from the pair style
  double *mass_src;    // per-atom masses of owned atoms
  int nmax_src;

  double *source_array() override { return mass_src; }
  void update_masses();
};

}    // namespace LAMMPS_NS

#endif
