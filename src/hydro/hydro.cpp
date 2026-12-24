#include "hydro.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include "sync.hpp"

namespace hydro::lagrangian {

using mesh::Index;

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

// The error cell_thermo throws for cell c, which failed one of its checks,
// named by its global index.
std::string thermo_failure(const HydroState& s, const FaceVectors& faces, Index c) {
  const std::string cell = "cell " + std::to_string(s.mesh.global_cell(c));
  const double volume = cell_volume(s.mesh, c, faces);
  if (!(volume > 0.0)) return cell + " has non-positive volume " + std::to_string(volume);
  const Vec3 v = cell_velocity(s, c);
  const double eps = s.total_energy[c] - 0.5 * dot(v, v);
  return cell + " has negative internal energy " + std::to_string(eps);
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

FaceVectors cell_face_vectors(const mesh::Mesh& m) {
  // Each face's vectors once, in its node order, then each cell's copy.
  std::vector<Vec3> per_face(m.face_nodes.size());
#pragma omp parallel for schedule(static)
  for (Index f = 0; f < m.num_faces(); ++f) {
    mesh::face_area_vectors(m, f, per_face.data() + m.face_node_offset[f]);
  }
  FaceVectors result(m.num_face_corners());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
      const Index f = m.cell_faces[j];
      const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
      const mesh::IndexRange fn = m.face_nodes_of(f);
      // The face's node order is the owner's; match by node id.
      for (const Index e : m.cell_face_corners_of(j)) {
        const Index p = m.cell_nodes[m.cell_face_corners[e]];
        Index k = 0;
        while (fn[k] != p) ++k;
        const Vec3& v = per_face[m.face_node_offset[f] + k];
        for (int d = 0; d < 3; ++d) result[e][d] = sign * v[d];
      }
    }
  }
  return result;
}

void corner_vectors(const mesh::Mesh& m, Index c, const FaceVectors& faces, Vec3* n) {
  const Index first = m.cell_node_offset[c];
  for (const Index g : m.corners(c)) n[g - first] = {0.0, 0.0, 0.0};
  for (const Index e : m.face_corners(c)) {
    Vec3& r = n[m.cell_face_corners[e] - first];
    for (int d = 0; d < 3; ++d) r[d] += faces[e][d];
  }
}

std::vector<Vec3> corner_vectors(const mesh::Mesh& m, Index c, const FaceVectors& faces) {
  std::vector<Vec3> n(m.corners(c).size());
  corner_vectors(m, c, faces, n.data());
  return n;
}

double cell_volume(const mesh::Mesh& m, Index c, const FaceVectors& faces) {
  // The corner vectors sum to zero, so positions may be taken relative to a
  // corner, which keeps round-off proportional to the cell size.
  std::array<Vec3, mesh::kMaxCellNodes> corners;
  corner_vectors(m, c, faces, corners.data());
  const mesh::IndexRange nodes = m.cell_nodes_of(c);
  const Vec3 origin = node_position(m, nodes[0]);
  double volume = 0.0;
  for (Index k = 1; k < nodes.size(); ++k) {
    const Vec3 x = node_position(m, nodes[k]);
    const Vec3 r = {x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]};
    volume += dot(r, corners[k]);
  }
  return volume / 3.0;
}

void sync_ghost_state(HydroState& s) {
  if (!s.mesh.partition) return;
  const Index n = s.mesh.num_cells();
  std::vector<std::array<double, 5>> state(n);
  for (Index c = 0; c < n; ++c) {
    state[c] = {s.mass[c], s.vel_x[c], s.vel_y[c], s.vel_z[c], s.total_energy[c]};
  }
  mesh::sync_ghost_cells(s.mesh, state);
  for (Index c = 0; c < n; ++c) {
    s.mass[c] = state[c][0];
    s.vel_x[c] = state[c][1];
    s.vel_y[c] = state[c][2];
    s.vel_z[c] = state[c][3];
    s.total_energy[c] = state[c][4];
  }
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
    s.mass[c] = density[c] * cell_volume(m, c, faces);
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
                       const FaceVectors& faces,
                       const eos::EOS& eos) {
  const Index num_cells = s.mesh.num_cells();
  CellThermo t;
  t.density.resize(num_cells);
  t.pressure.resize(num_cells);
  t.sound_speed.resize(num_cells);
  t.shock_coefficient.resize(num_cells);
  // The flow's energy scale: the largest specific total energy, over all
  // ranks (a ghost's is its owner's).
  double energy_scale = 0.0;
#pragma omp parallel for schedule(static) reduction(max : energy_scale)
  for (Index c = 0; c < num_cells; ++c) {
    energy_scale = std::max(energy_scale, std::abs(s.total_energy[c]));
  }
  energy_scale = mesh::global_reduce(s.mesh, energy_scale, sync::ReduceOp::Max);
  // No exception may leave a parallel loop: a failing cell is recorded, and
  // the lowest one, where a serial loop would have stopped, thrown after it.
  // Only this rank's cells are judged (a ghost fails on its owner too), and
  // every rank throws, for the lowest cell over all ranks.
  const mesh::Interval owned = s.mesh.owned_cells();
  Index failed = num_cells;
#pragma omp parallel for schedule(static) reduction(min : failed)
  for (Index c = 0; c < num_cells; ++c) {
    const bool judged = c >= owned.first && c < owned.last;
    const double volume = cell_volume(s.mesh, c, faces);
    if (!(volume > 0.0)) {
      if (judged) failed = std::min(failed, c);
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
        if (judged) failed = std::min(failed, c);
        continue;
      }
      eps = 0.0;
    }
    t.density[c] = rho;
    t.pressure[c] = eos.pressure(rho, eps);
    t.sound_speed[c] = eos.sound_speed(rho, eps);
    t.shock_coefficient[c] = eos.shock_coefficient(rho, eps);
  }
  const std::optional<std::string> failure = mesh::first_failure(
      s.mesh, failed < num_cells ? s.mesh.global_cell(failed) : sync::kNoFailure,
      failed < num_cells ? thermo_failure(s, faces, failed) : std::string());
  if (failure) throw NumericalFailure(*failure);
  return t;
}

CornerState first_order_corners(const HydroState& s, const CellThermo& thermo) {
  const mesh::Mesh& m = s.mesh;
  CornerState corners;
  corners.pressure.resize(m.num_corners());
  corners.velocity.resize(m.num_corners());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3 v = cell_velocity(s, c);
    for (const Index g : m.corners(c)) {
      corners.pressure[g] = thermo.pressure[c];
      corners.velocity[g] = v;
    }
  }
  return corners;
}

FaceCornerValues corner_impedances(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const std::vector<Vec3>& node_velocity) {
  return corner_impedances(s, faces, thermo, first_order_corners(s, thermo),
                           node_velocity);
}

FaceCornerValues corner_impedances(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  FaceCornerValues Z(m.num_face_corners());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const double rho = thermo.density[c];
    const double a = thermo.sound_speed[c];
    const double gamma = thermo.shock_coefficient[c];
    for (const Index e : m.face_corners(c)) {
      const Index g = m.cell_face_corners[e];
      const Vec3& v = corners.velocity[g];
      const Vec3& Vp = node_velocity[m.cell_nodes[g]];
      const Vec3& Sn = faces[e];
      const double S = std::sqrt(dot(Sn, Sn));
      const Vec3 dv = {Vp[0] - v[0], Vp[1] - v[1], Vp[2] - v[2]};
      const double jump = S == 0.0 ? 0.0 : std::abs(dot(dv, Sn)) / S;
      Z[e] = rho * (a + gamma * jump);
    }
  }
  return Z;
}

NodalSystem assemble_nodal_system(const HydroState& s,
                                  const FaceVectors& faces,
                                  const CellThermo& thermo,
                                  const FaceCornerValues& impedance) {
  return assemble_nodal_system(s, faces, first_order_corners(s, thermo), impedance);
}

NodalSystem assemble_nodal_system(const HydroState& s,
                                  const FaceVectors& faces,
                                  const CornerState& corners,
                                  const FaceCornerValues& impedance) {
  const mesh::Mesh& m = s.mesh;
  NodalSystem sys;
  sys.M.assign(m.num_nodes(), Mat3{});
  sys.B.assign(m.num_nodes(), Vec3{});
  for (Index e = 0; e < m.num_face_corners(); ++e) {
    const Index g = m.cell_face_corners[e];
    const double P = corners.pressure[g];
    const Vec3& v = corners.velocity[g];
    const Index p = m.cell_nodes[g];
    const double Z = impedance[e];
    // With Sn = S_pf n_pf: S_pf (n x n) = (Sn x Sn) / S_pf.
    const Vec3& Sn = faces[e];
    const double S = std::sqrt(dot(Sn, Sn));
    if (S == 0.0) continue;
    const double vn = dot(Sn, v) / S;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) sys.M[p][i][j] += Z * Sn[i] * Sn[j] / S;
      sys.B[p][i] += (P + Z * vn) * Sn[i];
    }
  }
  return sys;
}

std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const bc::BoundarySet& bcs,
                                   const StepTopology* topology) {
  return nodal_velocities(s, faces, thermo, first_order_corners(s, thermo), bcs, topology);
}

std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const FaceVectors& faces,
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
                                   const FaceVectors& faces,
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
  // locality. With ghosts (mesh::Partition), only the internal nodes, whose
  // gathers are complete, are solved, and the Newton iteration stops on the
  // largest residual and step over all ranks, so every rank iterates as one
  // would; the external nodes then take their owners' V_p.
  mesh::NodeCorners own;
  if (!topology) own = mesh::node_corners(m);
  const mesh::NodeCorners& nc = topology ? topology->corners : own;
  const auto solved = static_cast<Index>(nc.order.size());

  // Initial guess: the mean corner velocity of the cells at each node, moved
  // onto its walls (normal part as prescribed). The Newton steps are tangent
  // to the walls, so every iterate satisfies them.
  std::vector<Vec3> V(m.num_nodes());
#pragma omp parallel for schedule(static)
  for (Index i = 0; i < solved; ++i) {
    const Index p = nc.order[i];
    Vec3 sum{};
    for (Index e = nc.corner_offset[p]; e < nc.corner_offset[p + 1]; ++e) {
      const Vec3& v = corners.velocity[nc.corners[e]];
      for (int d = 0; d < 3; ++d) sum[d] += v[d];
    }
    const int count = nc.corner_offset[p + 1] - nc.corner_offset[p];
    for (int d = 0; d < 3; ++d) sum[d] /= count;
    V[p] = tangential(sum, bases[p]);
    for (int d = 0; d < 3; ++d) V[p][d] += boundary.wall_velocity[p][d];
  }

  const mesh::Interval owned = m.owned_cells();
  double speed = 0.0;
#pragma omp parallel for schedule(static) reduction(max : speed)
  for (Index c = owned.first; c < owned.last; ++c) {
    const Vec3 v = cell_velocity(s, c);
    speed = std::max(speed, std::sqrt(dot(v, v)) + thermo.sound_speed[c]);
  }
  speed = mesh::global_reduce(m, speed, sync::ReduceOp::Max);

  // Per corner face, fixed within the solve: S_pf and the corner velocity's
  // normal component.
  struct CornerFace {
    double area;
    double normal_velocity;
  };
  std::vector<CornerFace> corner_faces(m.num_face_corners());
#pragma omp parallel for schedule(static)
  for (Index e = 0; e < m.num_face_corners(); ++e) {
    const Vec3& Sn = faces[e];
    CornerFace& f = corner_faces[e];
    f.area = std::sqrt(dot(Sn, Sn));
    f.normal_velocity =
        f.area == 0.0 ? 0.0 : dot(Sn, corners.velocity[m.cell_face_corners[e]]) / f.area;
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
  const auto converged = [&] {
    mesh::sync_external_nodes(m, V);
    return V;
  };
  for (int iteration = 0; iteration < kMaxNewtonIterations; ++iteration) {
    // The largest nodal flux.
    double flux_scale = 0.0;
#pragma omp parallel for schedule(static) reduction(max : flux_scale)
    for (Index i = 0; i < solved; ++i) {
      const Index p = nc.order[i];
      MatPair mj{};
      Vec3 b{};
      double flux = 0.0;
      const Vec3& Vp = V[p];
      for (Index i_e = nc.face_offset[p]; i_e < nc.face_offset[p + 1]; ++i_e) {
        const Index e = nc.face_corners[i_e];
        const Index c = nc.face_corner_cells[i_e];
        const double rho = thermo.density[c];
        const double a = thermo.sound_speed[c];
        const double gamma = thermo.shock_coefficient[c];
        const Index corner = m.cell_face_corners[e];
        const Vec3& v = corners.velocity[corner];
        const Vec3& Sn = faces[e];
        const CornerFace& f = corner_faces[e];
        const Vec3 dv = {Vp[0] - v[0], Vp[1] - v[1], Vp[2] - v[2]};
        const double sn = std::abs(dot(dv, Sn));
        const double jump = f.area == 0.0 ? 0.0 : sn / f.area;
        const double Z = rho * (a + gamma * jump);
        const double P = corners.pressure[corner];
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
    for (Index i = 0; i < solved; ++i) {
      const Index p = nc.order[i];
      Vec3 r;
      for (int d = 0; d < 3; ++d) {
        const auto& row = MJ[p][d];
        r[d] = row[0][0] * V[p][0] + row[1][0] * V[p][1] + row[2][0] * V[p][2] - B[p][d];
      }
      R[p] = tangential(r, bases[p]);
      residual = std::max(residual, std::sqrt(dot(R[p], R[p])));
    }
    std::array<double, 2> test = {residual, flux_scale};
    mesh::global_reduce(m, test.data(), 2, sync::ReduceOp::Max);
    if (test[0] <= kNewtonTolerance * test[1]) return converged();

    double max_step = 0.0;
#pragma omp parallel for schedule(static) reduction(max : max_step)
    for (Index i = 0; i < solved; ++i) {
      const Index p = nc.order[i];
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
    max_step = mesh::global_reduce(m, max_step, sync::ReduceOp::Max);
    if (max_step <= kStepRoundoff * speed) return converged();
  }
  throw NumericalFailure("nodal solver: Newton did not converge in " +
                         std::to_string(kMaxNewtonIterations) + " iterations");
}

FaceCornerValues nodal_pressures(const HydroState& s,
                                 const FaceVectors& faces,
                                 const CellThermo& thermo,
                                 const FaceCornerValues& impedance,
                                 const std::vector<Vec3>& node_velocity) {
  return nodal_pressures(s, faces, first_order_corners(s, thermo), impedance,
                         node_velocity);
}

FaceCornerValues nodal_pressures(const HydroState& s,
                                 const FaceVectors& faces,
                                 const CornerState& corners,
                                 const FaceCornerValues& impedance,
                                 const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  FaceCornerValues P_cfp(m.num_face_corners());
#pragma omp parallel for schedule(static)
  for (Index e = 0; e < m.num_face_corners(); ++e) {
    const Index g = m.cell_face_corners[e];
    const double P = corners.pressure[g];
    const Vec3& v = corners.velocity[g];
    const Vec3& Vp = node_velocity[m.cell_nodes[g]];
    const Vec3& Sn = faces[e];
    const double S = std::sqrt(dot(Sn, Sn));
    const Vec3 dv = {v[0] - Vp[0], v[1] - Vp[1], v[2] - Vp[2]};
    P_cfp[e] = S == 0.0 ? P : P + impedance[e] * dot(dv, Sn) / S;
  }
  return P_cfp;
}

CornerVectors corner_forces(const HydroState& s, const FaceVectors& faces,
                            const CellThermo& thermo, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity) {
  return corner_forces(s, faces, first_order_corners(s, thermo), impedance,
                       node_velocity);
}

CornerVectors corner_forces(const HydroState& s, const FaceVectors& faces,
                            const CornerState& corners, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  const auto P_cfp = nodal_pressures(s, faces, corners, impedance, node_velocity);
  CornerVectors F(m.num_corners(), Vec3{});
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index e : m.face_corners(c)) {
      Vec3& f = F[m.cell_face_corners[e]];
      const Vec3& Sn = faces[e];
      for (int d = 0; d < 3; ++d) f[d] += P_cfp[e] * Sn[d];
    }
  }
  return F;
}

EnergyRate cell_energy_rate(const HydroState& s, Index c, const FaceVectors& faces,
                            const CornerState& corners, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  const Vec3 vc = cell_velocity(s, c);
  EnergyRate rate;
  for (const Index e : m.face_corners(c)) {
    const Index g = m.cell_face_corners[e];
    const Vec3& Vp = node_velocity[m.cell_nodes[g]];
    const Vec3& Sn = faces[e];
    // (V_p - V_c) . S_e n_e; with V~_g = V_c the jump below is exactly its
    // negative, so each term of D_c is a square.
    const Vec3 dv = {Vp[0] - vc[0], Vp[1] - vc[1], Vp[2] - vc[2]};
    const double flux = dot(dv, Sn);
    rate.work -= corners.pressure[g] * flux;
    const double S = std::sqrt(dot(Sn, Sn));
    if (S == 0.0) continue;
    const Vec3& v = corners.velocity[g];
    const Vec3 jump = {v[0] - Vp[0], v[1] - Vp[1], v[2] - Vp[2]};
    rate.production -= impedance[e] * dot(jump, Sn) / S * flux;
  }
  return rate;
}

void update_cells(HydroState& s,
                  const CornerVectors& forces,
                  const std::vector<Vec3>& node_velocity, double dt) {
  const mesh::Mesh& m = s.mesh;
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    Vec3 force = {0.0, 0.0, 0.0};
    double power = 0.0;
    for (const Index g : m.corners(c)) {
      const Vec3& F = forces[g];
      for (int d = 0; d < 3; ++d) force[d] += F[d];
      power += dot(F, node_velocity[m.cell_nodes[g]]);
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
