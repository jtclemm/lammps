/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS Development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

// unit tests for granular contact models with run_style respa.  Contact models
// with history (tangential, rolling, twisting springs) integrate the history in
// time, so they must use the timestep of the rRESPA level at which they are
// computed.  A granular pair style computed at the inner level, with no forces
// at the outer level, must then reproduce a verlet run with the inner
// timestep.  Granular walls are applied at the outermost level, so with no
// inner forces they must reproduce a verlet run with the outer timestep.
// The legacy gran/hooke/history and gran/hertz/history pair styles do not
// support run_style respa and must stop with an error.

#include "../testing/core.h"

#include "atom.h"
#include "info.h"
#include "library.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <mpi.h>
#include <string>
#include <vector>

bool verbose = false;

namespace LAMMPS_NS {

static constexpr int NLOOP  = 4;      // inner steps per outer step
static constexpr int NOUTER = 150;    // outer steps
static constexpr double DT  = 1.0e-4; // inner timestep
static constexpr double TOL = 1.0e-10;

struct PairModel {
    std::string name;     // label for messages
    std::string style;    // style name to check for availability
    std::string args;     // pair_style arguments
    std::string coeff;    // pair_coeff arguments after "* *"
};

static const std::vector<PairModel> pair_models = {
    {"granular hertz/material mindlin sds marshall", "granular", "granular",
     "hertz/material 1.0e5 0.3 0.3 tangential mindlin NULL 1.0 0.5 "
     "rolling sds 1.0e3 50.0 0.3 twisting marshall damping tsuji"},
    {"granular hooke linear_history", "granular", "granular",
     "hooke 1.0e4 50.0 tangential linear_history 8.0e3 0.5 0.4 damping mass_velocity"},
};

// legacy granular pair styles with contact history refuse run_style respa
static const std::vector<std::string> legacy_history_styles = {
    "gran/hooke/history 1.0e4 NULL 50.0 NULL 0.5 1",
    "gran/hertz/history 1.0e5 NULL 50.0 NULL 0.5 1",
};

struct WallModel {
    std::string name;     // label for messages
    std::string style;    // fix style name to check for availability
    std::string setup;    // commands defining the wall
};

static const std::string WALL_MODEL = "granular hertz/material 1.0e5 0.3 0.3 tangential mindlin "
                                      "NULL 1.0 0.5 rolling sds 1.0e3 50.0 0.3 twisting marshall "
                                      "damping tsuji";

static const std::vector<WallModel> wall_models = {
    {"wall/gran granular", "wall/gran", "fix w all wall/gran " + WALL_MODEL + " zplane -2.0 NULL"},
    {"wall/gran hooke/history", "wall/gran",
     "fix w all wall/gran hooke/history 1.0e4 NULL 50.0 NULL 0.5 1 zplane -2.0 NULL"},
    {"wall/gran/region granular", "wall/gran/region",
     "region wreg block -4.0 4.0 -4.0 4.0 -2.0 4.0 side in\n"
     "fix w all wall/gran/region " + WALL_MODEL + " region wreg"},
};

using State = std::vector<std::array<double, 9>>;    // x, v, omega per atom tag

class RespaGranularTest : public LAMMPSTest {
protected:
    void SetUp() override
    {
        testbinary = "RespaGranularTest";
        LAMMPSTest::SetUp();
        if (!info->has_style("pair", "granular")) GTEST_SKIP();
    }

    void commands(const std::string &lines)
    {
        for (const auto &line : utils::split_lines(lines))
            command(line);
    }

    // three overlapping spheres with sliding, rolling, and twisting motion
    void build_spheres()
    {
        command("clear");
        command("units lj");
        command("atom_style sphere");
        command("atom_modify map array");
        command("boundary f f f");
        command("comm_modify vel yes");
        command("region box block -5 5 -5 5 -5 5");
        command("create_box 1 box");
        command("create_atoms 1 single 0.0 0.0 0.0");
        command("create_atoms 1 single 0.995 0.02 0.0");
        command("create_atoms 1 single 0.03 0.994 0.04");
        command("set group all diameter 1.0 density 1.0");
        command("velocity all set 0.0 0.0 0.0");
        command("set atom 1 vx 0.1 vy 0.3 vz -0.2 omega 0.0 0.0 2.0");
        command("set atom 2 vx -0.1 vy -0.3 vz 0.1 omega 1.0 0.0 -1.0");
        command("set atom 3 vx 0.2 vy -0.1 vz 0.3 omega -0.5 1.5 0.0");
        command("neighbor 0.5 bin");
        command("neigh_modify delay 0 every 1 check yes");
    }

    // one sphere touching the z = -2 wall with sliding, rolling, and twisting motion
    void build_wall_sphere()
    {
        command("clear");
        command("units lj");
        command("atom_style sphere");
        command("atom_modify map array");
        command("boundary f f f");
        command("comm_modify vel yes");
        command("region box block -5 5 -5 5 -5 5");
        command("create_box 1 box");
        command("create_atoms 1 single 0.1 0.2 -1.505");
        command("set group all diameter 1.0 density 1.0");
        command("set atom 1 vx 0.3 vy 0.1 vz -0.2 omega 0.0 1.0 0.5");
        command("pair_style granular");
        command("pair_coeff * * hooke 1.0e4 50.0 tangential linear_nohistory 1.0 0.0");
        command("neighbor 0.5 bin");
    }

    State get_state()
    {
        auto *atom = lmp->atom;
        State state(atom->natoms);
        for (int i = 0; i < atom->nlocal; ++i) {
            auto &s = state[atom->tag[i] - 1];
            for (int k = 0; k < 3; ++k) {
                s[k]     = atom->x[i][k];
                s[k + 3] = atom->v[i][k];
                s[k + 6] = atom->omega[i][k];
            }
        }
        return state;
    }

    // verlet with timestep dt for nsteps
    void run_verlet(double dt, int nsteps)
    {
        command("fix 1 all nve/sphere");
        command(fmt::format("timestep {}", dt));
        command(fmt::format("run {} post no", nsteps));
    }

    // two level rRESPA, nloop inner steps of dt, for nouter outer steps
    void run_respa(const std::string &levels, double dt, int nouter)
    {
        command("fix 1 all nve/sphere");
        command(fmt::format("timestep {}", NLOOP * dt));
        command(fmt::format("run_style respa 2 {} {}", NLOOP, levels));
        command(fmt::format("run {} post no", nouter));
    }

    static void compare(const State &ref, const State &test, const std::string &label,
                        double &maxdiff)
    {
        static const char *names[] = {"x", "y", "z", "vx", "vy", "vz", "wx", "wy", "wz"};
        ASSERT_EQ(ref.size(), test.size());
        maxdiff = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            for (int k = 0; k < 9; ++k) {
                const double diff = std::fabs(ref[i][k] - test[i][k]);
                maxdiff           = std::max(maxdiff, diff);
                EXPECT_LE(diff, TOL * std::max(1.0, std::fabs(ref[i][k])))
                    << label << ": atom " << i + 1 << " " << names[k] << " " << ref[i][k]
                    << " vs " << test[i][k];
            }
        }
    }
};

// granular pair style alone at the inner level (respa pair keyword)
TEST_F(RespaGranularTest, PairInnerLevel)
{
    for (const auto &model : pair_models) {
        if (!info->has_style("pair", model.style)) continue;
        const std::string coeff = "pair_coeff * * " + model.coeff;

        BEGIN_HIDE_OUTPUT();
        build_spheres();
        command("pair_style " + model.args);
        command(coeff);
        run_verlet(DT, NLOOP * NOUTER);
        END_HIDE_OUTPUT();
        const auto ref = get_state();

        BEGIN_HIDE_OUTPUT();
        build_spheres();
        command("pair_style " + model.args);
        command(coeff);
        run_respa("pair 1", DT, NOUTER);
        END_HIDE_OUTPUT();

        double maxdiff;
        compare(ref, get_state(), model.name + " (respa pair 1)", maxdiff);
        if (verbose) std::cout << model.name << " max diff " << maxdiff << "\n";
    }
}

// granular pair style as hybrid sub-style at the inner level (respa hybrid keyword)
TEST_F(RespaGranularTest, HybridInnerLevel)
{
    for (const auto &model : pair_models) {
        if (!info->has_style("pair", model.style)) continue;
        const auto words = utils::split_words(model.args);

        BEGIN_HIDE_OUTPUT();
        build_spheres();
        command("pair_style " + model.args);
        command("pair_coeff * * " + model.coeff);
        run_verlet(DT, NLOOP * NOUTER);
        END_HIDE_OUTPUT();
        const auto ref = get_state();

        BEGIN_HIDE_OUTPUT();
        build_spheres();
        command("pair_style hybrid/overlay " + model.args + " zero 2.0");
        command("pair_coeff * * " + words[0] + " " + model.coeff);
        command("pair_coeff * * zero");
        run_respa("hybrid 1 2", DT, NOUTER);
        END_HIDE_OUTPUT();

        double maxdiff;
        compare(ref, get_state(), model.name + " (respa hybrid 1 2)", maxdiff);
        if (verbose) std::cout << model.name << " max diff " << maxdiff << "\n";
    }
}

// the legacy gran/*/history pair styles stop with an error
TEST_F(RespaGranularTest, LegacyHistoryErrors)
{
    for (const auto &args : legacy_history_styles) {
        const auto style = utils::split_words(args)[0];
        if (!info->has_style("pair", style)) continue;
        SCOPED_TRACE(style);
        BEGIN_HIDE_OUTPUT();
        build_spheres();
        command("pair_style " + args);
        command("pair_coeff * *");
        command("fix 1 all nve/sphere");
        command("run_style respa 2 4 pair 1");
        END_HIDE_OUTPUT();
        TEST_FAILURE(".*ERROR: Pair styles gran/hooke/history and gran/hertz/history are not "
                     "compatible with run_style respa.*",
                     command("run 1 post no"););
    }
}

// granular walls are applied at the outermost level
TEST_F(RespaGranularTest, WallOuterLevel)
{
    for (const auto &model : wall_models) {
        if (!info->has_style("fix", model.style)) continue;

        BEGIN_HIDE_OUTPUT();
        build_wall_sphere();
        commands(model.setup);
        run_verlet(NLOOP * DT, NOUTER);
        END_HIDE_OUTPUT();
        const auto ref = get_state();

        BEGIN_HIDE_OUTPUT();
        build_wall_sphere();
        commands(model.setup);
        run_respa("pair 1", DT, NOUTER);
        END_HIDE_OUTPUT();

        double maxdiff;
        compare(ref, get_state(), model.name + " (respa)", maxdiff);
        if (verbose) std::cout << model.name << " max diff " << maxdiff << "\n";
    }
}

} // namespace LAMMPS_NS

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    ::testing::InitGoogleMock(&argc, argv);

    // handle arguments passed via environment variable
    if (const char *var = getenv("TEST_ARGS")) {
        std::vector<std::string> env = LAMMPS_NS::utils::split_words(var);
        for (auto arg : env) {
            if (arg == "-v") verbose = true;
        }
    }
    if ((argc > 1) && (std::string(argv[1]) == "-v")) verbose = true;

    const int rv = RUN_ALL_TESTS();
    lammps_kokkos_finalize();
    MPI_Finalize();
    return rv;
}
