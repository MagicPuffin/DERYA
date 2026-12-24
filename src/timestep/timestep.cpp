#include "timestep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "sync.hpp"

namespace hydro::timestep {

using mesh::Index;

namespace {

// Relative round-off below which dV_c/dt counts as zero.
constexpr double kRateRoundoff = 1e-12;

double dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

}  // namespace

double characteristic_length(const mesh::Mesh& m, Index c, const lagrangian::FaceVectors& faces,
                             double volume) {
  // A side's cell faces are consecutive (an octant face split against finer
  // cells is several), and its area is theirs together.
  double largest = 0.0;
  const Index last = m.cell_face_offset[c + 1];
  for (Index j = m.cell_face_offset[c]; j < last;) {
    const int side = m.cell_face_side[j];
    double area = 0.0;
    for (; j < last && m.cell_face_side[j] == side; ++j) {
      for (const Index e : m.cell_face_corners_of(j)) area += std::sqrt(dot(faces[e], faces[e]));
    }
    largest = std::max(largest, area);
  }
  return volume / largest;
}

double stable_dt(const lagrangian::HydroState& s, const eos::EOS& eos,
                 const std::vector<Vec3>& node_velocity, double dt_prev,
                 const TimestepParams& params) {
  const mesh::Mesh& m = s.mesh;
  const auto faces = lagrangian::cell_face_vectors(m);
  const auto thermo = lagrangian::cell_thermo(s, faces, eos);
  double dt = std::min(params.max_growth * dt_prev, params.dt_max);
  // This rank's cells, then the least over all ranks.
  const mesh::Interval owned = m.owned_cells();
#pragma omp parallel for schedule(static) reduction(min : dt)
  for (Index c = owned.first; c < owned.last; ++c) {
    const double volume = lagrangian::cell_volume(m, c, faces);
    const double a = thermo.sound_speed[c];
    if (a > 0.0) {
      dt = std::min(dt, params.cfl * characteristic_length(m, c, faces, volume) / a);
    }
    if (node_velocity.empty()) continue;
    std::array<Vec3, mesh::kMaxCellNodes> n;
    lagrangian::corner_vectors(m, c, faces, n.data());
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    double rate = 0.0, magnitude = 0.0;
    for (Index k = 0; k < nodes.size(); ++k) {
      const double term = dot(n[k], node_velocity[nodes[k]]);
      rate += term;
      magnitude += std::abs(term);
    }
    // A rigid translation gives dV/dt = 0 only up to round-off of its terms.
    if (std::abs(rate) > kRateRoundoff * magnitude) {
      dt = std::min(dt, params.volume_fraction * volume / std::abs(rate));
    }
  }
  dt = mesh::global_reduce(m, dt, sync::ReduceOp::Min);
  if (!std::isfinite(dt)) {
    throw std::runtime_error("stable_dt: no criterion limits dt (set dt_max or dt_prev)");
  }
  return dt;
}

}  // namespace hydro::timestep
