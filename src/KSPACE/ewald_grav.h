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

#ifdef KSPACE_CLASS
// clang-format off
KSpaceStyle(ewald/grav,EwaldGrav);
// clang-format on
#else

#ifndef LMP_EWALD_GRAV_H
#define LMP_EWALD_GRAV_H

#include "ewald.h"
#include "kspace_grav.h"

namespace LAMMPS_NS {

// Ewald for Newtonian gravity, see kspace_grav.cpp

class EwaldGrav : public KSpaceGrav<Ewald> {
 public:
  EwaldGrav(class LAMMPS *lmp) : KSpaceGrav<Ewald>(lmp) {}
};

}    // namespace LAMMPS_NS

#endif
#endif
