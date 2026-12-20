#include "hydro.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace hydro::lagrangian {

using mesh::Index;
using mesh::kFacesPerCell;
using mesh::kHexFaceNodes;
using mesh::kNodesPerCell;
using mesh::kNodesPerFace;

namespace {

double dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vec3 node_position(const mesh::Mesh& m, Index p) {
  return {m.node_x[p], m.node_y[p], m.node_z[p]};
}

Vec3 cell_velocity(const HydroState& s, Index c) {
  return {s.vel_x[c], s.vel_y[c], s.vel_z[c]};
}

// Relative round-off allowed in eps = E - |V|^2/2 (see cell_thermo).
constexpr double kEnergyRoundoff = 1e-13;

// Newton solve of the nodal system (see nodal_velocities). Converged when the
// tangential residual is below kNewtonTolerance times the largest nodal flux
// sum_c sum_f S_pf (|P_c| + Z_cfp |s_cfp|) over the mesh, so that cold,
// quiescent nodes are judged against the flow as a whole. Also converged when
// the step is at round-off, kStepRoundoff max_c (|V_c| + a_c): where the
// Jacobian is singular the residual and the flux scale vanish together.
constexpr double kStepRoundoff = 1e-14;
constexpr int kMaxNewtonIterations = 50;
constexpr double kNewtonTolerance = 1e-13;
// Relative regularization of the Newton Jacobian, for nodes where it is
// singular (cold cells moving alike): the step then has no component along
// the null space, so V_p keeps its initial value there.
constexpr double kNewtonRegularization = 1e-8;
// Smallest Jacobian trace for which that regularization is a normal double.
// Below it the Jacobian is treated as singular and V_p keeps its value: on a
// skewed mesh, cold gas ahead of a shock carries velocity precursors that
// decay to subnormal values (1e-315 and below), where the regularization
// underflows to zero and the elimination divides 0 by 0. An underflow guard,
// not a physical scale.
constexpr double kMinJacobianTrace =
    std::numeric_limits<double>::min() / kNewtonRegularization;

// The error cell_thermo throws for cell c, which failed one of its checks.
std::runtime_error thermo_failure(const HydroState& s,
                                  const std::vector<CellFaceVectors>& faces, Index c) {
  const double volume = cell_volume(s.mesh, c, faces[c]);
  if (!(volume > 0.0)) {
    return std::runtime_error("cell " + std::to_string(c) + " has non-positive volume " +
                              std::to_string(volume));
  }
  const Vec3 v = cell_velocity(s, c);
  const double eps = s.total_energy[c] - 0.5 * dot(v, v);
  return std::runtime_error("cell " + std::to_string(c) + " has negative internal energy " +
                            std::to_string(eps));
}

// Component of x tangent to the (orthonormal) wall normals of the basis.
Vec3 tangential(Vec3 x, const bc::WallBasis& basis) {
  for (int k = 0; k < basis.walls; ++k) {
    const Vec3& w = basis.vectors[k];
    const double xn = dot(x, w);
    for (int d = 0; d < 3; ++d) x[d] -= xn * w[d];
  }
  return x;
}

}  // namespace

std::vector<CellFaceVectors> cell_face_vectors(const mesh::Mesh& m) {
  std::vector<CellFaceVectors> result(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      const Index f = m.cell_faces[c][l];
      const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
      const auto vecs = mesh::face_area_vectors(m, f);
      // The face's node order is the owner's; match by node id.
      for (int n = 0; n < kNodesPerFace; ++n) {
        const Index p = m.cell_nodes[c][kHexFaceNodes[l][n]];
        int k = 0;
        while (m.face_nodes[f][k] != p) ++k;
        for (int d = 0; d < 3; ++d) result[c][l][n][d] = sign * vecs[k][d];
      }
    }
  }
  return result;
}

std::array<Vec3, kNodesPerCell> corner_vectors(const CellFaceVectors& s) {
  std::array<Vec3, kNodesPerCell> result{};
  for (int l = 0; l < kFacesPerCell; ++l) {
    for (int n = 0; n < kNodesPerFace; ++n) {
      Vec3& r = result[kHexFaceNodes[l][n]];
      for (int d = 0; d < 3; ++d) r[d] += s[l][n][d];
    }
  }
  return result;
}

double cell_volume(const mesh::Mesh& m, Index c, const CellFaceVectors& s) {
  // The corner vectors sum to zero, so positions may be taken relative to a
  // corner, which keeps round-off proportional to the cell size.
  const auto corners = corner_vectors(s);
  const Vec3 origin = node_position(m, m.cell_nodes[c][0]);
  double volume = 0.0;
  for (int k = 1; k < kNodesPerCell; ++k) {
    const Vec3 x = node_position(m, m.cell_nodes[c][k]);
    const Vec3 r = {x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]};
    volume += dot(r, corners[k]);
  }
  return volume / 3.0;
}

HydroState make_state(mesh::Mesh m, const std::vector<double>& density,
                      const std::vector<double>& vel_x,
                      const std::vector<double>& vel_y,
                      const std::vector<double>& vel_z,
                      const std::vector<double>& internal_energy) {
  const auto faces = cell_face_vectors(m);
  HydroState s;
  s.mass.resize(m.num_cells());
  s.total_energy.resize(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) {
    s.mass[c] = density[c] * cell_volume(m, c, faces[c]);
    s.total_energy[c] =
        internal_energy[c] +
        0.5 * (vel_x[c] * vel_x[c] + vel_y[c] * vel_y[c] + vel_z[c] * vel_z[c]);
  }
  s.mesh = std::move(m);
  s.vel_x = vel_x;
  s.vel_y = vel_y;
  s.vel_z = vel_z;
  return s;
}

CellThermo cell_thermo(const HydroState& s,
                       const std::vector<CellFaceVectors>& faces,
                       const eos::EOS& eos) {
  const Index num_cells = s.mesh.num_cells();
  CellThermo t;
  t.density.resize(num_cells);
  t.pressure.resize(num_cells);
  t.sound_speed.resize(num_cells);
  t.shock_coefficient.resize(num_cells);
  // The flow's energy scale: the largest specific total energy.
  double energy_scale = 0.0;
#pragma omp parallel for schedule(static) reduction(max : energy_scale)
  for (Index c = 0; c < num_cells; ++c) {
    energy_scale = std::max(energy_scale, std::abs(s.total_energy[c]));
  }
  // No exception may leave a parallel loop: a failing cell is recorded, and
  // the lowest one, where a serial loop would have stopped, thrown after it.
  Index failed = num_cells;
#pragma omp parallel for schedule(static) reduction(min : failed)
  for (Index c = 0; c < num_cells; ++c) {
    const double volume = cell_volume(s.mesh, c, faces[c]);
    if (!(volume > 0.0)) {
      failed = std::min(failed, c);
      continue;
    }
    const Vec3 v = cell_velocity(s, c);
    const double rho = s.mass[c] / volume;
    const double kinetic = 0.5 * dot(v, v);
    double eps = s.total_energy[c] - kinetic;
    // eps is a difference of numbers of size `kinetic`, so in a cold, moving
    // gas it comes out a few ulp negative; and E_c is a sum of energy
    // fluxes of the flow's size, so a cold cell next to a shock holds
    // round-off of that size. Both are clamped, more is an error.
    if (eps < 0.0) {
      if (eps < -kEnergyRoundoff * std::max(kinetic, energy_scale)) {
        failed = std::min(failed, c);
        continue;
      }
      eps = 0.0;
    }
    t.density[c] = rho;
    t.pressure[c] = eos.pressure(rho, eps);
    t.sound_speed[c] = eos.sound_speed(rho, eps);
    t.shock_coefficient[c] = eos.shock_coefficient(rho, eps);
  }
  if (failed < num_cells) throw thermo_failure(s, faces, failed);
  return t;
}

CornerState first_order_corners(const HydroState& s, const CellThermo& thermo) {
  const Index num_cells = s.mesh.num_cells();
  CornerState corners;
  corners.pressure.resize(num_cells);
  corners.velocity.resize(num_cells);
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < num_cells; ++c) {
    corners.pressure[c].fill(thermo.pressure[c]);
    corners.velocity[c].fill(cell_velocity(s, c));
  }
  return corners;
}

std::vector<CornerValues> corner_impedances(const HydroState& s,
                                            const std::vector<CellFaceVectors>& faces,
                                            const CellThermo& thermo,
                                            const std::vector<Vec3>& node_velocity) {
  return corner_impedances(s, faces, thermo, first_order_corners(s, thermo),
                           node_velocity);
}

std::vector<CornerValues> corner_impedances(const HydroState& s,
                                            const std::vector<CellFaceVectors>& faces,
                                            const CellThermo& thermo,
                                            const CornerState& corners,
                                            const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  std::vector<CornerValues> Z(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const double rho = thermo.density[c];
    const double a = thermo.sound_speed[c];
    const double gamma = thermo.shock_coefficient[c];
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        const int corner = kHexFaceNodes[l][n];
        const Vec3& v = corners.velocity[c][corner];
        const Vec3& Vp = node_velocity[m.cell_nodes[c][corner]];
        const Vec3& Sn = faces[c][l][n];
        const double S = std::sqrt(dot(Sn, Sn));
        const Vec3 dv = {Vp[0] - v[0], Vp[1] - v[1], Vp[2] - v[2]};
        const double jump = S == 0.0 ? 0.0 : std::abs(dot(dv, Sn)) / S;
        Z[c][l][n] = rho * (a + gamma * jump);
      }
    }
  }
  return Z;
}

NodalSystem assemble_nodal_system(const HydroState& s,
                                  const std::vector<CellFaceVectors>& faces,
                                  const CellThermo& thermo,
                                  const std::vector<CornerValues>& impedance) {
  return assemble_nodal_system(s, faces, first_order_corners(s, thermo), impedance);
}

NodalSystem assemble_nodal_system(const HydroState& s,
                                  const std::vector<CellFaceVectors>& faces,
                                  const CornerState& corners,
                                  const std::vector<CornerValues>& impedance) {
  const mesh::Mesh& m = s.mesh;
  NodalSystem sys;
  sys.M.assign(m.num_nodes(), Mat3{});
  sys.B.assign(m.num_nodes(), Vec3{});
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        const int corner = kHexFaceNodes[l][n];
        const double P = corners.pressure[c][corner];
        const Vec3& v = corners.velocity[c][corner];
        const Index p = m.cell_nodes[c][corner];
        const double Z = impedance[c][l][n];
        // With Sn = S_pf n_pf: S_pf (n x n) = (Sn x Sn) / S_pf.
        const Vec3& Sn = faces[c][l][n];
        const double S = std::sqrt(dot(Sn, Sn));
        if (S == 0.0) continue;
        const double vn = dot(Sn, v) / S;
        for (int i = 0; i < 3; ++i) {
          for (int j = 0; j < 3; ++j) sys.M[p][i][j] += Z * Sn[i] * Sn[j] / S;
          sys.B[p][i] += (P + Z * vn) * Sn[i];
        }
      }
    }
  }
  return sys;
}

std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const std::vector<CellFaceVectors>& faces,
                                   const CellThermo& thermo,
                                   const bc::BoundarySet& bcs,
                                   const StepTopology* topology) {
  return nodal_velocities(s, faces, thermo, first_order_corners(s, thermo), bcs, topology);
}

std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const std::vector<CellFaceVectors>& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const bc::BoundarySet& bcs,
                                   const StepTopology* topology) {
  return nodal_velocities(s, faces, thermo, corners,
                          nodal_boundary(s.mesh, bcs, thermo), topology);
}

NodalBoundary nodal_boundary(const mesh::Mesh& m, const bc::BoundarySet& bcs,
                             const CellThermo& thermo) {
  NodalBoundary boundary;
  bc::WallConstraints walls = bc::wall_constraints(m, bcs);
  boundary.wall_velocity = std::move(walls.velocity);
  boundary.wall_bases.resize(m.num_nodes());
#pragma omp parallel for schedule(static)
  for (Index p = 0; p < m.num_nodes(); ++p) {
    boundary.wall_bases[p] = bc::wall_basis(walls.normals[p]);
  }
  boundary.pressure_forces = bc::pressure_bc_forces(m, bcs, thermo.pressure);
  return boundary;
}

std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const std::vector<CellFaceVectors>& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const NodalBoundary& boundary,
                                   const StepTopology* topology) {
  // Per node, Eq. 4 reads R_p(V_p) = M_p V_p - B_p
  //   = sum_c sum_f S_pf [Z_cfp s_cfp - P_c] n_pf (+ outflow terms) = 0,
  // with s_cfp = (V_p - V_c) . n_pf, up to a wall-normal reaction (P_c, V_c
  // being the corner values, so P~_c(x_p), V~_c(x_p) at second order). Each term is
  // the gradient of the convex rho (a s^2/2 + Gamma |s|^3/3) - P s, and the
  // Jacobian is J_p = sum S_pf rho_c (a_c + 2 Gamma_c |s_cfp|) (n_pf x n_pf).
  const mesh::Mesh& m = s.mesh;
  const auto& bases = boundary.wall_bases;
  // The sums per node are gathers over its corners, in the order of a loop
  // over the cells (mesh::node_corners), so each node adds its terms as that
  // loop would and the nodes are independent; they run in nc.order, for
  // locality.
  mesh::NodeCorners own;
  if (!topology) own = mesh::node_corners(m);
  const mesh::NodeCorners& nc = topology ? topology->corners : own;

  // Initial guess: the mean corner velocity of the cells at each node, moved
  // onto its walls (normal part as prescribed). The Newton steps are tangent
  // to the walls, so every iterate satisfies them.
  std::vector<Vec3> V(m.num_nodes());
#pragma omp parallel for schedule(static)
  for (Index i = 0; i < m.num_nodes(); ++i) {
    const Index p = nc.order[i];
    Vec3 sum{};
    for (Index e = nc.corner_offset[p]; e < nc.corner_offset[p + 1]; ++e) {
      const Index c = nc.corners[e] / kNodesPerCell;
      const Vec3& v = corners.velocity[c][nc.corners[e] % kNodesPerCell];
      for (int d = 0; d < 3; ++d) sum[d] += v[d];
    }
    const int count = nc.corner_offset[p + 1] - nc.corner_offset[p];
    for (int d = 0; d < 3; ++d) sum[d] /= count;
    V[p] = tangential(sum, bases[p]);
    for (int d = 0; d < 3; ++d) V[p][d] += boundary.wall_velocity[p][d];
  }

  double speed = 0.0;
#pragma omp parallel for schedule(static) reduction(max : speed)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3 v = cell_velocity(s, c);
    speed = std::max(speed, std::sqrt(dot(v, v)) + thermo.sound_speed[c]);
  }

  // Per corner face, fixed within the solve: S_pf and the corner velocity's
  // normal component.
  struct CornerFace {
    double area;
    double normal_velocity;
  };
  using CornerFaces =
      std::array<std::array<CornerFace, kNodesPerFace>, kFacesPerCell>;
  std::vector<CornerFaces> corner_faces(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        const int corner = kHexFaceNodes[l][n];
        const Vec3& Sn = faces[c][l][n];
        CornerFace& f = corner_faces[c][l][n];
        f.area = std::sqrt(dot(Sn, Sn));
        f.normal_velocity = f.area == 0.0 ? 0.0 : dot(Sn, corners.velocity[c][corner]) / f.area;
      }
    }
  }

  // Kept across the iterations: the system M_p V_p = B_p at the current V
  // (Z_cfp as in corner_impedances), the residual, and the Jacobian J_p,
  // whose impedances are rho_c (a_c + 2 Gamma_c |s_cfp|); with them, the
  // nodal flux sum_c sum_f S_pf (|P_c| + Z_cfp |s_cfp|) of the convergence
  // test. M_p and J_p are accumulated as pairs, entry [i][j] = {M_p[i][j],
  // J_p[i][j]}, so that the compiler can do both divisions by S_pf in one
  // instruction.
  using Pair = double __attribute__((vector_size(2 * sizeof(double))));
  using MatPair = std::array<std::array<Pair, 3>, 3>;
  std::vector<MatPair> MJ(m.num_nodes());
  std::vector<Vec3> B(m.num_nodes());
  std::vector<Vec3> R(m.num_nodes());
  for (int iteration = 0; iteration < kMaxNewtonIterations; ++iteration) {
    // The largest nodal flux.
    double flux_scale = 0.0;
#pragma omp parallel for schedule(static) reduction(max : flux_scale)
    for (Index i = 0; i < m.num_nodes(); ++i) {
      const Index p = nc.order[i];
      MatPair mj{};
      Vec3 b{};
      double flux = 0.0;
      const Vec3& Vp = V[p];
      for (Index e = nc.face_offset[p]; e < nc.face_offset[p + 1]; ++e) {
        const Index c = nc.face_corners[e] / mesh::kFaceCornersPerCell;
        const int l = nc.face_corners[e] % mesh::kFaceCornersPerCell / kNodesPerFace;
        const int n = nc.face_corners[e] % kNodesPerFace;
        const double rho = thermo.density[c];
        const double a = thermo.sound_speed[c];
        const double gamma = thermo.shock_coefficient[c];
        const int corner = kHexFaceNodes[l][n];
        const Vec3& v = corners.velocity[c][corner];
        const Vec3& Sn = faces[c][l][n];
        const CornerFace& f = corner_faces[c][l][n];
        const Vec3 dv = {Vp[0] - v[0], Vp[1] - v[1], Vp[2] - v[2]};
        const double sn = std::abs(dot(dv, Sn));
        const double jump = f.area == 0.0 ? 0.0 : sn / f.area;
        const double Z = rho * (a + gamma * jump);
        const double P = corners.pressure[c][corner];
        flux += f.area * std::abs(P) + Z * sn;
        // With Sn = S_pf n_pf: S_pf (n x n) = (Sn x Sn) / S_pf.
        if (f.area == 0.0) continue;
        const Pair Zpair = {Z, rho * (a + 2.0 * gamma * jump)};
        for (int i = 0; i < 3; ++i) {
          for (int j = 0; j < 3; ++j) mj[i][j] += Zpair * Sn[i] * Sn[j] / f.area;
          b[i] += (P + Z * f.normal_velocity) * Sn[i];
        }
      }
      MJ[p] = mj;
      B[p] = b;
      flux_scale = std::max(flux_scale, flux);
    }
    bc::apply_pressure_forces(boundary.pressure_forces, B);
    double residual = 0.0;
#pragma omp parallel for schedule(static) reduction(max : residual)
    for (Index p = 0; p < m.num_nodes(); ++p) {
      Vec3 r;
      for (int d = 0; d < 3; ++d) {
        const auto& row = MJ[p][d];
        r[d] = row[0][0] * V[p][0] + row[1][0] * V[p][1] + row[2][0] * V[p][2] - B[p][d];
      }
      R[p] = tangential(r, bases[p]);
      residual = std::max(residual, std::sqrt(dot(R[p], R[p])));
    }
    if (residual <= kNewtonTolerance * flux_scale) return V;

    double max_step = 0.0;
#pragma omp parallel for schedule(static) reduction(max : max_step)
    for (Index p = 0; p < m.num_nodes(); ++p) {
      Mat3 A;
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) A[i][j] = MJ[p][i][j][1];
      }
      const double trace = A[0][0] + A[1][1] + A[2][2];
      if (!(trace >= kMinJacobianTrace)) continue;
      for (int d = 0; d < 3; ++d) A[d][d] += kNewtonRegularization * trace;
      const Vec3 step = bc::solve_tangential(A, R[p], bases[p]);
      for (int d = 0; d < 3; ++d) V[p][d] -= step[d];
      max_step = std::max(max_step, std::sqrt(dot(step, step)));
    }
    if (max_step <= kStepRoundoff * speed) return V;
  }
  throw std::runtime_error("nodal solver: Newton did not converge in " +
                           std::to_string(kMaxNewtonIterations) + " iterations");
}

std::vector<CornerValues> nodal_pressures(const HydroState& s,
                                          const std::vector<CellFaceVectors>& faces,
                                          const CellThermo& thermo,
                                          const std::vector<CornerValues>& impedance,
                                          const std::vector<Vec3>& node_velocity) {
  return nodal_pressures(s, faces, first_order_corners(s, thermo), impedance,
                         node_velocity);
}

std::vector<CornerValues> nodal_pressures(const HydroState& s,
                                          const std::vector<CellFaceVectors>& faces,
                                          const CornerState& corners,
                                          const std::vector<CornerValues>& impedance,
                                          const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  std::vector<CornerValues> P_cfp(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        const int corner = kHexFaceNodes[l][n];
        const double P = corners.pressure[c][corner];
        const Vec3& v = corners.velocity[c][corner];
        const Vec3& Vp = node_velocity[m.cell_nodes[c][corner]];
        const Vec3& Sn = faces[c][l][n];
        const double S = std::sqrt(dot(Sn, Sn));
        const Vec3 dv = {v[0] - Vp[0], v[1] - Vp[1], v[2] - Vp[2]};
        P_cfp[c][l][n] = S == 0.0 ? P : P + impedance[c][l][n] * dot(dv, Sn) / S;
      }
    }
  }
  return P_cfp;
}

std::vector<std::array<Vec3, kNodesPerCell>> corner_forces(
    const HydroState& s, const std::vector<CellFaceVectors>& faces,
    const CellThermo& thermo, const std::vector<CornerValues>& impedance,
    const std::vector<Vec3>& node_velocity) {
  return corner_forces(s, faces, first_order_corners(s, thermo), impedance,
                       node_velocity);
}

std::vector<std::array<Vec3, kNodesPerCell>> corner_forces(
    const HydroState& s, const std::vector<CellFaceVectors>& faces,
    const CornerState& corners, const std::vector<CornerValues>& impedance,
    const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  const auto P_cfp = nodal_pressures(s, faces, corners, impedance, node_velocity);
  std::vector<std::array<Vec3, kNodesPerCell>> F(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        const int k = kHexFaceNodes[l][n];
        const Vec3& Sn = faces[c][l][n];
        for (int d = 0; d < 3; ++d) F[c][k][d] += P_cfp[c][l][n] * Sn[d];
      }
    }
  }
  return F;
}

void update_cells(HydroState& s,
                  const std::vector<std::array<Vec3, kNodesPerCell>>& forces,
                  const std::vector<Vec3>& node_velocity, double dt) {
  const mesh::Mesh& m = s.mesh;
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    Vec3 force = {0.0, 0.0, 0.0};
    double power = 0.0;
    for (int k = 0; k < kNodesPerCell; ++k) {
      const Vec3& F = forces[c][k];
      for (int d = 0; d < 3; ++d) force[d] += F[d];
      power += dot(F, node_velocity[m.cell_nodes[c][k]]);
    }
    const double scale = dt / s.mass[c];
    s.vel_x[c] -= scale * force[0];
    s.vel_y[c] -= scale * force[1];
    s.vel_z[c] -= scale * force[2];
    s.total_energy[c] -= scale * power;
  }
}

void move_nodes(mesh::Mesh& m, const std::vector<Vec3>& node_velocity, double dt) {
#pragma omp parallel for schedule(static)
  for (Index p = 0; p < m.num_nodes(); ++p) {
    m.node_x[p] += dt * node_velocity[p][0];
    m.node_y[p] += dt * node_velocity[p][1];
    m.node_z[p] += dt * node_velocity[p][2];
  }
}

std::vector<Vec3> lagrangian_step(HydroState& s, const bc::BoundarySet& bcs,
                     const eos::EOS& eos, double dt, const StepTopology* topology) {
  const auto faces = cell_face_vectors(s.mesh);
  const CellThermo thermo = cell_thermo(s, faces, eos);
  const auto V = nodal_velocities(s, faces, thermo, bcs, topology);
  // Z at the converged V_p, so that the corner forces balance at each node.
  const auto Z = corner_impedances(s, faces, thermo, V);
  const auto F = corner_forces(s, faces, thermo, Z, V);
  update_cells(s, F, V, dt);
  move_nodes(s.mesh, V, dt);
  return V;
}

}  // namespace hydro::lagrangian
