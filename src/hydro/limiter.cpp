#include "limiter.hpp"

#include <algorithm>
#include <array>
#include <cmath>

#include "gradients.hpp"

namespace hydro::lagrangian {

using mesh::Index;

namespace {

// gamma_j of barth_jespersen for one extrapolated value b, from the range
// [lo, hi] of the control values.
double barth_jespersen_factor(double lo, double hi, double b, double reference) {
  const double db = b - reference;
  double gamma = 1.0;
  if (db > 0.0) {
    gamma = std::min((hi - reference) / db, 1.0);
  } else if (db < 0.0) {
    gamma = std::min((lo - reference) / db, 1.0);
  }
  return gamma;
}

// barth_jespersen from the range [lo, hi] of the control values.
template <class Values>
double barth_jespersen_range(double lo, double hi, const Values& extrapolated,
                             double reference) {
  double chi = 1.0;
  for (const double b : extrapolated) {
    chi = std::min(chi, barth_jespersen_factor(lo, hi, b, reference));
  }
  return chi;
}

// The range of control values, taken one value at a time, as
// std::minmax_element finds it (the first smallest, the last largest), so
// that the limiters need no array of controls per cell (decisions.md, "No
// heap allocation per node or per cell in a step").
struct ControlRange {
  double lo;
  double hi;
  explicit ControlRange(double first) : lo(first), hi(first) {}
  void add(double x) {
    if (x < lo) lo = x;
    if (!(x < hi)) hi = x;
  }
};

}  // namespace

double barth_jespersen(const std::vector<double>& controls,
                       const std::vector<double>& extrapolated, double reference) {
  if (extrapolated.empty()) return 1.0;
  const auto [lo, hi] = std::minmax_element(controls.begin(), controls.end());
  return barth_jespersen_range(*lo, *hi, extrapolated, reference);
}

NodeNeighborhoods node_neighborhoods(const mesh::Mesh& m) {
  // The cells at each node, flat, in increasing order.
  std::vector<Index> node_offset(m.num_nodes() + 1, 0);
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index p : m.cell_nodes_of(c)) ++node_offset[p + 1];
  }
  for (Index p = 0; p < m.num_nodes(); ++p) node_offset[p + 1] += node_offset[p];
  std::vector<Index> node_cells(node_offset.back());
  std::vector<Index> next(node_offset.begin(), node_offset.end() - 1);
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index p : m.cell_nodes_of(c)) node_cells[next[p]++] = c;
  }
  NodeNeighborhoods nbr;
  nbr.offset.reserve(m.num_cells() + 1);
  nbr.offset.push_back(0);
  std::vector<Index> around;
  for (Index c = 0; c < m.num_cells(); ++c) {
    around.clear();
    for (const Index p : m.cell_nodes_of(c)) {
      around.insert(around.end(), node_cells.begin() + node_offset[p],
                    node_cells.begin() + node_offset[p + 1]);
    }
    std::sort(around.begin(), around.end());
    around.erase(std::unique(around.begin(), around.end()), around.end());
    nbr.cells.insert(nbr.cells.end(), around.begin(), around.end());
    nbr.offset.push_back(static_cast<Index>(nbr.cells.size()));
  }
  return nbr;
}

namespace {

// Offset x_p - x_c of node p from a cell's reconstruction point.
Vec3 node_offset(const mesh::Mesh& m, Index p, const Vec3& xc) {
  return {m.node_x[p] - xc[0], m.node_y[p] - xc[1], m.node_z[p] - xc[2]};
}

double dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// |V_c| at or below this fraction of the largest |V_c'| over C(P(c)) counts
// as V_c = 0 in velocity_limiters (decisions.md, "Limiter: SP-V"). Such a
// V_c is whatever reached the cell first, round-off (Sod, 1e-17) or the
// precursor of an arriving wave (Sedov, 2e-7, tangential), not the flow
// whose gradient is to be limited. Task 13 had 1e-8, enough for round-off
// only; Sedov at order 2 then fails, as at 1e-6. On Sedov at 30x30 every
// value from 1e-5 to 3e-1 runs, with the same L1 to 3e-4 relative; 1e-2 is
// inside that band, not at its edge.
constexpr double kNegligibleSpeed = 1e-2;

// a / |a|, or the zero vector for a = 0.
Vec3 unit(const Vec3& a) {
  const double n = std::sqrt(dot(a, a));
  if (n == 0.0) return Vec3{};
  return {a[0] / n, a[1] / n, a[2] / n};
}

// Whether cell face j (mesh::Mesh) is on a prescribed-pressure boundary.
bool pressure_face(const mesh::Mesh& m, const bc::BoundarySet& bcs, Index j) {
  const int side = m.face_boundary[m.cell_faces[j]];
  return side != mesh::kInteriorFace && bcs[side].type == bc::BoundaryType::Pressure;
}

// pressure_limiters, with the nodal pressures of c's pressure-boundary faces
// among its controls when nodal_pressure (and bcs) are given.
std::vector<double> limit_pressure(const mesh::Mesh& m,
                                   const std::vector<double>& pressure,
                                   const std::vector<Vec3>& pressure_gradient,
                                   const FaceCornerValues* nodal_pressure,
                                   const bc::BoundarySet* bcs,
                                   const NodeNeighborhoods& nbr) {
  const auto xc = cell_centers(m);
  std::vector<double> chi(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    // C(P(c)) includes c, so it is never empty.
    ControlRange controls(pressure[*nbr[c].begin()]);
    for (const Index d : nbr[c]) controls.add(pressure[d]);
    if (nodal_pressure) {
      for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
        if (!pressure_face(m, *bcs, j)) continue;
        for (const Index e : m.cell_face_corners_of(j)) controls.add((*nodal_pressure)[e]);
      }
    }
    // barth_jespersen over the extrapolations to c's nodes.
    double factor = 1.0;
    for (const Index p : m.cell_nodes_of(c)) {
      const double extrapolated = pressure[c] + dot(pressure_gradient[c], node_offset(m, p, xc[c]));
      factor = std::min(factor, barth_jespersen_factor(controls.lo, controls.hi, extrapolated,
                                                       pressure[c]));
    }
    chi[c] = factor;
  }
  return chi;
}

// |v - (v . u) u|, the part of v across the unit vector u.
double across_norm(const Vec3& v, const Vec3& u) {
  const double along = dot(v, u);
  const Vec3 w = {v[0] - along * u[0], v[1] - along * u[1], v[2] - along * u[2]};
  return std::sqrt(dot(w, w));
}

// velocity_limiters, with the node velocities of c's pressure-boundary faces
// among its controls when node_velocity (and bcs) are given, and the previous
// step's there too when previous_velocity is not empty. With split, also the
// factors of split_velocity_limiters across u_c, and u_c (chi is its along).
std::vector<double> limit_velocity(const mesh::Mesh& m,
                                   const std::vector<double>& vel_x,
                                   const std::vector<double>& vel_y,
                                   const std::vector<double>& vel_z,
                                   const std::vector<Mat3>& velocity_gradient,
                                   const std::vector<Vec3>& pressure_gradient,
                                   const std::vector<Vec3>* node_velocity,
                                   const bc::BoundarySet* bcs,
                                   const std::vector<Vec3>& previous_velocity,
                                   const NodeNeighborhoods& nbr,
                                   SplitVelocityLimiters* split = nullptr) {
  const auto xc = cell_centers(m);
  std::vector<double> chi(m.num_cells());
  if (split) {
    split->across.resize(m.num_cells());
    split->direction.resize(m.num_cells());
  }
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3 Vc = {vel_x[c], vel_y[c], vel_z[c]};
    // V_c small against the surrounding speeds has no meaningful direction:
    // mirror cells of a 1D flow would project on different round-off
    // vectors, and a tangential precursor hides the incoming gradient.
    double speed = 0.0;
    for (const Index d : nbr[c]) {
      speed = std::max(speed, std::sqrt(vel_x[d] * vel_x[d] + vel_y[d] * vel_y[d] +
                                        vel_z[d] * vel_z[d]));
    }
    Vec3 u{};
    if (std::sqrt(dot(Vc, Vc)) > kNegligibleSpeed * speed) u = unit(Vc);
    if (u == Vec3{}) u = unit(pressure_gradient[c]);
    if (u == Vec3{}) u = {1.0, 0.0, 0.0};

    const auto projected = [&](Index d) {
      return vel_x[d] * u[0] + vel_y[d] * u[1] + vel_z[d] * u[2];
    };
    ControlRange controls(projected(*nbr[c].begin()));
    for (const Index d : nbr[c]) controls.add(projected(d));
    if (node_velocity) {
      for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
        if (!pressure_face(m, *bcs, j)) continue;
        for (const Index e : m.cell_face_corners_of(j)) {
          const Index p = m.cell_nodes[m.cell_face_corners[e]];
          controls.add(dot((*node_velocity)[p], u));
          if (!previous_velocity.empty()) controls.add(dot(previous_velocity[p], u));
        }
      }
    }
    // (V_c + G r) . u = V_c . u + (G^T u) . r.
    const Mat3& G = velocity_gradient[c];
    Vec3 Gtu{};
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 3; ++i) Gtu[j] += G[i][j] * u[i];
    }
    const double reference = dot(Vc, u);
    double factor = 1.0;
    for (const Index p : m.cell_nodes_of(c)) {
      const double extrapolated = reference + dot(Gtu, node_offset(m, p, xc[c]));
      factor = std::min(factor,
                        barth_jespersen_factor(controls.lo, controls.hi, extrapolated, reference));
    }
    chi[c] = factor;
    if (!split) continue;

    // The part across u: Barth-Jespersen on its length, the controls' parts
    // across u giving the room, about a reference of zero (V_c's own part
    // across u, zero unless u is a fallback direction).
    double room = 0.0;
    for (const Index d : nbr[c]) {
      room = std::max(room, across_norm({vel_x[d], vel_y[d], vel_z[d]}, u));
    }
    if (node_velocity) {
      for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
        if (!pressure_face(m, *bcs, j)) continue;
        for (const Index e : m.cell_face_corners_of(j)) {
          const Index p = m.cell_nodes[m.cell_face_corners[e]];
          room = std::max(room, across_norm((*node_velocity)[p], u));
          if (!previous_velocity.empty()) {
            room = std::max(room, across_norm(previous_velocity[p], u));
          }
        }
      }
    }
    double across = 1.0;
    for (const Index p : m.cell_nodes_of(c)) {
      const Vec3 r = node_offset(m, p, xc[c]);
      Vec3 dv;
      for (int i = 0; i < 3; ++i) dv[i] = G[i][0] * r[0] + G[i][1] * r[1] + G[i][2] * r[2];
      across = std::min(across, barth_jespersen_factor(0.0, room, across_norm(dv, u), 0.0));
    }
    split->across[c] = across;
    split->direction[c] = u;
  }
  return chi;
}

}  // namespace

std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient) {
  return limit_pressure(m, pressure, pressure_gradient, nullptr, nullptr,
                        node_neighborhoods(m));
}

std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const FaceCornerValues& nodal_pressure,
                                      const bc::BoundarySet& bcs) {
  return limit_pressure(m, pressure, pressure_gradient, &nodal_pressure, &bcs,
                        node_neighborhoods(m));
}

std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const FaceCornerValues& nodal_pressure,
                                      const bc::BoundarySet& bcs,
                                      const NodeNeighborhoods& neighborhoods) {
  return limit_pressure(m, pressure, pressure_gradient, &nodal_pressure, &bcs,
                        neighborhoods);
}

std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient) {
  return limit_velocity(m, vel_x, vel_y, vel_z, velocity_gradient, pressure_gradient,
                        nullptr, nullptr, {}, node_neighborhoods(m));
}

std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const std::vector<Vec3>& node_velocity,
                                      const bc::BoundarySet& bcs,
                                      const std::vector<Vec3>& previous_velocity) {
  return limit_velocity(m, vel_x, vel_y, vel_z, velocity_gradient, pressure_gradient,
                        &node_velocity, &bcs, previous_velocity, node_neighborhoods(m));
}

std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const std::vector<Vec3>& node_velocity,
                                      const bc::BoundarySet& bcs,
                                      const std::vector<Vec3>& previous_velocity,
                                      const NodeNeighborhoods& neighborhoods) {
  return limit_velocity(m, vel_x, vel_y, vel_z, velocity_gradient, pressure_gradient,
                        &node_velocity, &bcs, previous_velocity, neighborhoods);
}

SplitVelocityLimiters split_velocity_limiters(const mesh::Mesh& m,
                                              const std::vector<double>& vel_x,
                                              const std::vector<double>& vel_y,
                                              const std::vector<double>& vel_z,
                                              const std::vector<Mat3>& velocity_gradient,
                                              const std::vector<Vec3>& pressure_gradient) {
  SplitVelocityLimiters split;
  split.along = limit_velocity(m, vel_x, vel_y, vel_z, velocity_gradient, pressure_gradient,
                               nullptr, nullptr, {}, node_neighborhoods(m), &split);
  return split;
}

SplitVelocityLimiters split_velocity_limiters(const mesh::Mesh& m,
                                              const std::vector<double>& vel_x,
                                              const std::vector<double>& vel_y,
                                              const std::vector<double>& vel_z,
                                              const std::vector<Mat3>& velocity_gradient,
                                              const std::vector<Vec3>& pressure_gradient,
                                              const std::vector<Vec3>& node_velocity,
                                              const bc::BoundarySet& bcs,
                                              const std::vector<Vec3>& previous_velocity,
                                              const NodeNeighborhoods& neighborhoods) {
  SplitVelocityLimiters split;
  split.along = limit_velocity(m, vel_x, vel_y, vel_z, velocity_gradient, pressure_gradient,
                               &node_velocity, &bcs, previous_velocity, neighborhoods, &split);
  return split;
}

}  // namespace hydro::lagrangian
