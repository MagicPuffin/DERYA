#include "gradients.hpp"

namespace hydro::lagrangian {

using mesh::Index;

std::vector<Vec3> cell_centers(const mesh::Mesh& m) {
  std::vector<Vec3> x(m.num_cells(), Vec3{});
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      x[c][0] += m.node_x[p];
      x[c][1] += m.node_y[p];
      x[c][2] += m.node_z[p];
    }
    for (int d = 0; d < 3; ++d) x[c][d] /= nodes.size();
  }
  return x;
}

CellGradients cell_gradients(const mesh::Mesh& m,
                             const FaceVectors& faces,
                             const FaceCornerValues& nodal_pressure,
                             const std::vector<Vec3>& node_velocity) {
  CellGradients g;
  g.pressure.assign(m.num_cells(), Vec3{});
  g.velocity.assign(m.num_cells(), Mat3{});
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    Vec3& gp = g.pressure[c];
    Mat3& gv = g.velocity[c];
    for (const Index e : m.face_corners(c)) {
      const Vec3& Sn = faces[e];
      const double P = nodal_pressure[e];
      const Vec3& Vp = node_velocity[m.cell_nodes[m.cell_face_corners[e]]];
      for (int j = 0; j < 3; ++j) {
        gp[j] += P * Sn[j];
        for (int i = 0; i < 3; ++i) gv[i][j] += Vp[i] * Sn[j];
      }
    }
    const double inv_volume = 1.0 / cell_volume(m, c, faces);
    for (int j = 0; j < 3; ++j) {
      gp[j] *= inv_volume;
      for (int i = 0; i < 3; ++i) gv[i][j] *= inv_volume;
    }
  }
  return g;
}

namespace {

// reconstructed_corners, the corner velocity being limit(c, V_c, dV) with
// dV = (grad V)_c (x_p - x_c).
template <class VelocityLimit>
CornerState reconstruct(const HydroState& s, const CellThermo& thermo,
                        const CellGradients& gradients,
                        const std::vector<double>& pressure_limiter, VelocityLimit limit) {
  const mesh::Mesh& m = s.mesh;
  const auto centers = cell_centers(m);
  CornerState corners;
  corners.pressure.resize(m.num_corners());
  corners.velocity.resize(m.num_corners());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3& xc = centers[c];
    const Vec3& gp = gradients.pressure[c];
    const Mat3& gv = gradients.velocity[c];
    const Vec3 v = {s.vel_x[c], s.vel_y[c], s.vel_z[c]};
    for (const Index g : m.corners(c)) {
      const Index p = m.cell_nodes[g];
      const Vec3 dx = {m.node_x[p] - xc[0], m.node_y[p] - xc[1], m.node_z[p] - xc[2]};
      const double dp = gp[0] * dx[0] + gp[1] * dx[1] + gp[2] * dx[2];
      corners.pressure[g] = thermo.pressure[c] + pressure_limiter[c] * dp;
      Vec3 dv;
      for (int i = 0; i < 3; ++i) dv[i] = gv[i][0] * dx[0] + gv[i][1] * dx[1] + gv[i][2] * dx[2];
      corners.velocity[g] = limit(c, v, dv);
    }
  }
  return corners;
}

}  // namespace

CornerState reconstructed_corners(const HydroState& s, const CellThermo& thermo,
                                  const CellGradients& gradients,
                                  const std::vector<double>& pressure_limiter,
                                  const std::vector<double>& velocity_limiter) {
  return reconstruct(s, thermo, gradients, pressure_limiter,
                     [&](Index c, const Vec3& v, const Vec3& dv) {
                       const double chi = velocity_limiter[c];
                       return Vec3{v[0] + chi * dv[0], v[1] + chi * dv[1], v[2] + chi * dv[2]};
                     });
}

CornerState reconstructed_corners(const HydroState& s, const CellThermo& thermo,
                                  const CellGradients& gradients,
                                  const std::vector<double>& pressure_limiter,
                                  const SplitVelocityLimiters& velocity_limiter) {
  return reconstruct(s, thermo, gradients, pressure_limiter,
                     [&](Index c, const Vec3& v, const Vec3& dv) {
                       const Vec3& u = velocity_limiter.direction[c];
                       const double along = dv[0] * u[0] + dv[1] * u[1] + dv[2] * u[2];
                       const double a = velocity_limiter.along[c] * along;
                       const double b = velocity_limiter.across[c];
                       Vec3 w;
                       for (int i = 0; i < 3; ++i) {
                         w[i] = v[i] + a * u[i] + b * (dv[i] - along * u[i]);
                       }
                       return w;
                     });
}

}  // namespace hydro::lagrangian
