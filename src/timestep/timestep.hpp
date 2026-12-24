#pragma once

#include <limits>
#include <vector>

#include "eos.hpp"
#include "hydro.hpp"

namespace hydro::timestep {

using lagrangian::Vec3;

// Timestep control of the Lagrangian step (the paper gives none; EUCCLHYD
// practice, see decisions.md, "Lagrangian timestep"):
//   dt^{n+1} = min(C_cfl min_c lambda_c / a_c, C_V min_c V_c / |dV_c/dt|,
//                  C_M dt^n, dt_max).
struct TimestepParams {
  double cfl = 0.25;             // C_cfl
  double volume_fraction = 0.1;  // C_V, the largest relative volume change
  double max_growth = 1.01;      // C_M
  double dt_max = std::numeric_limits<double>::infinity();
};

// lambda_c = V_c / (largest face area) of cell c, the face area being the
// sum of its nodal areas S_pf (faces, lagrangian::cell_face_vectors): the
// shortest edge of a box cell. A face is one side of the cell's octant
// (mesh::Mesh::cell_face_side), all its parts where it is split against
// finer cells, so lambda_c of a cube is its edge whatever its neighbors.
double characteristic_length(const mesh::Mesh& m, mesh::Index c,
                             const lagrangian::FaceVectors& faces, double volume);

// Largest stable dt for the state s, given the nodal velocities of the step
// just taken (dV_c/dt = sum_p n_cp . V_p, by the GCL) and its dt^n. Cells
// with a_c = 0 or dV_c/dt = 0 give no CFL or volume limit. node_velocity may
// be empty (the first step): the volume criterion is skipped, and dt_prev
// is then the initial dt (or infinity). Over this rank's cells, then the
// least over the mesh's ranks (mesh::global_reduce). Throws
// std::runtime_error if no criterion gives a finite dt (a cold gas at rest
// with no dt_prev or dt_max).
double stable_dt(const lagrangian::HydroState& s, const eos::EOS& eos,
                 const std::vector<Vec3>& node_velocity, double dt_prev,
                 const TimestepParams& params = {});

}  // namespace hydro::timestep
