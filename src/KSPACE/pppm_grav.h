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
KSpaceStyle(pppm/grav,PPPMGrav);
// clang-format on
#else

#ifndef LMP_PPPM_GRAV_H
#define LMP_PPPM_GRAV_H

#include "kspace_grav.h"
#include "pppm.h"

namespace LAMMPS_NS {

// PPPM for Newtonian gravity, see kspace_grav.cpp

class PPPMGrav : public KSpaceGrav<PPPM> {
 public:
  PPPMGrav(class LAMMPS *lmp) : KSpaceGrav<PPPM>(lmp) {}
};

}    // namespace LAMMPS_NS

#endif
#endif
