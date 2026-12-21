// The Lagrangian scheme on forest meshes with hanging nodes (Task 35): cells
// of several levels, faces split against finer cells, edge-hanging nodes on
// faces between equal cells (Forest::mesh, paper Sec. 4.2.3). A hanging node
// is an ordinary node of every cell it is on, so the scheme needs nothing
// new; these check that it holds.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

#include "bc.hpp"
#include "eos.hpp"
#include "forest.hpp"
#include "gradients.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "scheme.hpp"
#include "timestep.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::bc::Mat3;
using hydro::eos::IdealGasEOS;
using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::lagrangian::CellThermo;
using hydro::lagrangian::FaceCornerValues;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::Limiter;
using hydro::lagrangian::Scheme;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::cell_centers;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::cell_gradients;
using hydro::lagrangian::cell_thermo;
using hydro::lagrangian::cell_volume;
using hydro::lagrangian::corner_forces;
using hydro::lagrangian::corner_impedances;
using hydro::lagrangian::corner_vectors;
using hydro::lagrangian::make_state;
using hydro::lagrangian::nodal_velocities;
using hydro::lagrangian::reconstructed_corners;
using hydro::lagrangian::scheme_step;
using hydro::lagrangian::second_order_fluxes;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::MeshMapping;
using hydro::mesh::StructuredMeshSpec;

namespace {

constexpr BoundaryType kSym = BoundaryType::Symmetry;
constexpr BoundaryType kOut = BoundaryType::Outflow;
const BoundarySet kSodBcs = {kOut, kOut, kSym, kSym, kSym, kSym};
const BoundarySet kClosedBox = {kSym, kSym, kSym, kSym, kSym, kSym};

void check_vec(const Vec3& actual, const Vec3& expected, double tol) {
  for (int d = 0; d < 3; ++d) CHECK_THAT(actual[d], WithinAbs(expected[d], tol));
}

Vec3 node_position(const Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }

// The box [0,3]x[0,1]x[0,0.5] on 3 x 2 x 2 trees, the tree at (0, 0, 1)
// refined to level 2 and balanced: cells of levels 0, 1 and 2 (the trees at
// i = 2 stay at level 0), faces split against finer cells and 5- to 8-node
// faces.
const StructuredMeshSpec kBox{3, 2, 2, 0.0, 3.0, 0.0, 1.0, 0.0, 0.5};

ForestMesh three_level_mesh() {
  Forest forest(3, 2, 2);
  forest.refine_tree(forest.tree_at(0, 0, 1), 2);
  forest.balance();
  return forest.mesh(kBox);
}

// three_level_mesh with every node off the box's boundary, hanging nodes
// included, displaced by a smooth non-affine perturbation, a tenth of the
// finest cells' size: non-planar faces, no two cells alike.
Mesh distorted_three_level_mesh() {
  Mesh m = three_level_mesh().mesh;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    const bool interior = x > 0.0 && x < 3.0 && y > 0.0 && y < 1.0 && z > 0.0 && z < 0.5;
    if (!interior) continue;
    m.node_x[p] += 0.02 * std::sin(2.0 * y + 3.0 * z);
    m.node_y[p] += 0.01 * std::cos(x + 5.0 * z);
    m.node_z[p] += 0.005 * std::sin(x * y);
  }
  return m;
}

// A quarter annulus r in [0.5, 1] on 3 x 6 x 1 trees, one tree refined once.
Mesh polar_patch_mesh() {
  StructuredMeshSpec spec{3, 6, 1, 0.5, 1.0, 0.0, 90.0, 0.0, 0.1};
  spec.mapping = MeshMapping::Polar;
  Forest forest(3, 6, 1);
  forest.refine_tree(forest.tree_at(1, 2, 0), 1);
  forest.balance();
  return forest.mesh(spec).mesh;
}

// The cells with hanging nodes, so a test can say it saw some.
Index cells_with_hanging_nodes(const Mesh& m) {
  Index count = 0;
  for (Index c = 0; c < m.num_cells(); ++c) count += m.corners(c).size() > 8;
  return count;
}

HydroState uniform_state(Mesh m, double rho, double eps) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  return make_state(std::move(m), std::vector<double>(n, rho), std::vector<double>(n, 0.0),
                    std::vector<double>(n, 0.0), std::vector<double>(n, 0.0),
                    std::vector<double>(n, eps));
}

// A smooth but non-uniform state.
HydroState wavy_state(Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (std::size_t c = 0; c < n; ++c) {
    rho[c] = 1.0 + 0.5 * std::sin(1.7 * c);
    vx[c] = 0.3 * std::cos(2.3 * c);
    vy[c] = -0.2 * std::sin(0.9 * c);
    vz[c] = 0.1 * std::cos(1.1 * c);
    eps[c] = 2.0 + std::cos(0.7 * c);
  }
  return make_state(std::move(m), rho, vx, vy, vz, eps);
}

double total_volume(const Mesh& m) {
  const auto faces = cell_face_vectors(m);
  double v = 0.0;
  for (Index c = 0; c < m.num_cells(); ++c) v += cell_volume(m, c, faces);
  return v;
}

double total_energy(const HydroState& s) {
  double e = 0.0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) e += s.mass[c] * s.total_energy[c];
  return e;
}

}  // namespace

TEST_CASE("hanging nodes: the meshes of these tests", "[hanging]") {
  const Mesh m = distorted_three_level_mesh();
  CHECK(cells_with_hanging_nodes(m) > 10);
  const auto faces = cell_face_vectors(m);
  for (Index c = 0; c < m.num_cells(); ++c) CHECK(cell_volume(m, c, faces) > 0.0);
  CHECK(cells_with_hanging_nodes(polar_patch_mesh()) > 0);
}

TEST_CASE("hanging nodes: linear fields, Green gradients and reconstruction exact",
          "[hanging]") {
  // Thesis Appendix A.2: 1/V_c sum_p sum_f S_pf x_p (x) n_pf = Id on any
  // closed polyhedron, so nodal values of a linear field give its gradient
  // in every cell, hanging nodes and split faces included. The
  // reconstruction P~_c(x_p) = P_c + (grad P)_c . (x_p - x_c) about the node
  // average x_c of all the cell's nodes (decisions.md, "The forest behind
  // Mesh", Luca 2026-12-21) then gives the field at every node of the cell
  // when P_c is the field at x_c, as initial_state samples it.
  const Mesh m = distorted_three_level_mesh();
  const auto faces = cell_face_vectors(m);
  const Vec3 a = {0.7, -1.3, 2.1};
  const auto f = [&](const Vec3& x) { return 4.0 + a[0] * x[0] + a[1] * x[1] + a[2] * x[2]; };
  const Mat3 A = {{{1.0, -0.5, 0.25}, {2.0, 0.3, -1.1}, {-0.4, 0.9, 1.7}}};
  const Vec3 b = {0.2, -0.6, 1.5};
  const auto v = [&](const Vec3& x) {
    Vec3 r;
    for (int i = 0; i < 3; ++i) r[i] = b[i] + A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return r;
  };
  FaceCornerValues P(m.num_face_corners());
  for (Index e = 0; e < m.num_face_corners(); ++e) {
    P[e] = f(node_position(m, m.cell_nodes[m.cell_face_corners[e]]));
  }
  std::vector<Vec3> V(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) V[p] = v(node_position(m, p));
  const auto g = cell_gradients(m, faces, P, V);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c << ", " << m.corners(c).size() << " nodes");
    check_vec(g.pressure[c], a, 1e-11);
    for (int i = 0; i < 3; ++i) check_vec(g.velocity[c][i], A[i], 1e-11);
  }

  const auto xc = cell_centers(m);
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> vx(n), vy(n), vz(n);
  CellThermo thermo;
  thermo.pressure.resize(n);
  for (std::size_t c = 0; c < n; ++c) {
    const Vec3 vc = v(xc[c]);
    vx[c] = vc[0];
    vy[c] = vc[1];
    vz[c] = vc[2];
    thermo.pressure[c] = f(xc[c]);
  }
  const HydroState s = make_state(m, std::vector<double>(n, 1.0), vx, vy, vz,
                                  std::vector<double>(n, 1.0));
  const std::vector<double> unlimited(n, 1.0);
  const auto corners = reconstructed_corners(s, thermo, g, unlimited, unlimited);
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index k : m.corners(c)) {
      INFO("cell " << c << ", corner " << k);
      const Vec3 x = node_position(m, m.cell_nodes[k]);
      CHECK_THAT(corners.pressure[k], WithinAbs(f(x), 1e-12));
      check_vec(corners.velocity[k], v(x), 1e-12);
    }
  }
}

TEST_CASE("hanging nodes: n_cp = dV_c/dx_p at every corner (GCL)", "[hanging]") {
  // As test_hydro's hex check: the corner vectors are the volume's gradient
  // with respect to the node positions, hanging nodes included, so the
  // volume a step's node motion sweeps is the one the cell update sees.
  Mesh m = distorted_three_level_mesh();
  const double h = 1e-6;
  const auto faces = cell_face_vectors(m);
  Index checked = 0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    if (m.corners(c).size() == 8 && c % 7 != 0) continue;  // every cell with hanging nodes
    const auto n = corner_vectors(m, c, faces);
    Vec3 closure = {0.0, 0.0, 0.0};
    for (const Vec3& v : n) {
      for (int d = 0; d < 3; ++d) closure[d] += v[d];
    }
    check_vec(closure, {0.0, 0.0, 0.0}, 1e-15);
    for (Index k = 0; k < m.corners(c).size(); ++k) {
      const Index p = m.cell_nodes_of(c)[k];
      std::vector<double>* coord[3] = {&m.node_x, &m.node_y, &m.node_z};
      Vec3 grad;
      for (int d = 0; d < 3; ++d) {
        double& x = (*coord[d])[p];
        const double x0 = x;
        x = x0 + h;
        const double v_plus = cell_volume(m, c, cell_face_vectors(m));
        x = x0 - h;
        const double v_minus = cell_volume(m, c, cell_face_vectors(m));
        x = x0;
        grad[d] = (v_plus - v_minus) / (2.0 * h);
      }
      INFO("cell " << c << ", corner " << k);
      check_vec(n[k], grad, 1e-9);
    }
    ++checked;
  }
  CHECK(checked > cells_with_hanging_nodes(m));
}

TEST_CASE("hanging nodes: a uniform state at rest stays at rest, both orders", "[hanging]") {
  // Across levels: every node, hanging ones included, sees forces that sum
  // to zero, so nothing moves.
  const IdealGasEOS eos(1.4);
  for (const int order : {1, 2}) {
    for (const bool polar : {false, true}) {
      INFO("order " << order << (polar ? ", polar" : ", distorted Cartesian"));
      HydroState s = uniform_state(polar ? polar_patch_mesh() : distorted_three_level_mesh(),
                                   1.0, 2.5);
      const Mesh initial = s.mesh;
      std::vector<Vec3> previous;
      for (int step = 0; step < 10; ++step) {
        previous = scheme_step(s, kSodBcs, eos, 0.0, 0.002, Scheme{order, Limiter::SpV}, {},
                               previous);
      }
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        INFO("cell " << c);
        check_vec({s.vel_x[c], s.vel_y[c], s.vel_z[c]}, {0.0, 0.0, 0.0}, 1e-14);
        CHECK_THAT(s.total_energy[c], WithinAbs(2.5, 1e-13));
      }
      for (Index p = 0; p < s.mesh.num_nodes(); ++p) {
        INFO("node " << p);
        check_vec(node_position(s.mesh, p), node_position(initial, p), 1e-15);
      }
    }
  }
}

TEST_CASE("hanging nodes: forces balance at every interior node, both orders",
          "[hanging]") {
  // Momentum conservation (Eq. 4): at a node on no boundary face the corner
  // forces of its cells sum to zero, a hanging node's too (a node of four
  // fine cells and of the coarse cell whose face it hangs on). On the
  // boundary they balance a wall's reaction or an outflow's pressure.
  const IdealGasEOS eos(1.4);
  const HydroState s = wavy_state(distorted_three_level_mesh());
  const Mesh& m = s.mesh;
  std::vector<bool> on_boundary(m.num_nodes(), false);
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] == hydro::mesh::kInteriorFace) continue;
    for (const Index p : m.face_nodes_of(f)) on_boundary[p] = true;
  }
  const auto faces = cell_face_vectors(m);
  const auto thermo = cell_thermo(s, faces, eos);
  const auto V1 = nodal_velocities(s, faces, thermo, kSodBcs);
  const auto Z1 = corner_impedances(s, faces, thermo, V1);
  const auto first = corner_forces(s, faces, thermo, Z1, V1);
  const auto second = second_order_fluxes(s, kSodBcs, eos, Limiter::SpV).forces;
  for (const auto* forces : {&first, &second}) {
    INFO((forces == &first ? "order 1" : "order 2"));
    double scale = 0.0;
    for (const Vec3& F : *forces) {
      for (int d = 0; d < 3; ++d) scale = std::max(scale, std::abs(F[d]));
    }
    std::vector<Vec3> sum(m.num_nodes(), Vec3{0.0, 0.0, 0.0});
    for (Index g = 0; g < m.num_corners(); ++g) {
      for (int d = 0; d < 3; ++d) sum[m.cell_nodes[g]][d] += (*forces)[g][d];
    }
    Index interior = 0, hanging = 0;
    std::vector<bool> past_corners(m.num_nodes(), false);
    for (Index c = 0; c < m.num_cells(); ++c) {
      for (Index k = 8; k < m.corners(c).size(); ++k) past_corners[m.cell_nodes_of(c)[k]] = true;
    }
    for (Index p = 0; p < m.num_nodes(); ++p) {
      if (on_boundary[p]) continue;
      hanging += past_corners[p];
      INFO("node " << p);
      check_vec(sum[p], {0.0, 0.0, 0.0}, 1e-13 * scale);
      ++interior;
    }
    CHECK(interior > 0);
    CHECK(hanging > 0);
  }
}

TEST_CASE("hanging nodes: closed box conserves mass, volume and energy, both orders",
          "[hanging]") {
  const IdealGasEOS eos(1.4);
  for (const int order : {1, 2}) {
    INFO("order " << order);
    HydroState s = wavy_state(distorted_three_level_mesh());
    const auto vx0 = s.vel_x;
    const auto mass0 = s.mass;
    const double e0 = total_energy(s);
    const double v0 = total_volume(s.mesh);
    std::vector<Vec3> previous;
    for (int step = 0; step < 50; ++step) {
      previous = scheme_step(s, kClosedBox, eos, 0.0, 5e-4, Scheme{order, Limiter::SpV}, {},
                             previous);
    }
    CHECK(s.mass == mass0);
    CHECK_THAT(total_energy(s), WithinRel(e0, 1e-13));
    CHECK_THAT(total_volume(s.mesh), WithinRel(v0, 1e-13));
    double moved = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      moved = std::max(moved, std::abs(s.vel_x[c] - vx0[c]));
    }
    CHECK(moved > 1e-3);
  }
}

TEST_CASE("hanging nodes: lambda_c of a cube is its edge, its faces split or not",
          "[hanging]") {
  // The paper's Fig. 4 mesh (test_forest.cpp): 8 cubes of edge 1/2, then 3
  // of edge 1, two with a side against four of the small ones.
  Forest forest(2, 2, 1);
  forest.refine_tree(forest.tree_at(0, 0, 0), 1);
  const Mesh m = forest.mesh({2, 2, 1, 0.0, 2.0, 0.0, 2.0, 0.0, 1.0}).mesh;
  const auto faces = cell_face_vectors(m);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    const double edge = c < 8 ? 0.5 : 1.0;
    CHECK_THAT(hydro::timestep::characteristic_length(m, c, faces, cell_volume(m, c, faces)),
               WithinRel(edge, 1e-14));
  }
}
