// The single-material swept-face remap (Task 36; paper Sec. 3.2, 3.4-3.7):
// the swept volumes and cell geometry it is built on, the least-squares
// gradients, and the remap itself (a uniform state, conservation, the FCR
// bounds, a linear field, outflow faces, sub-stepping).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

#include "bc.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "limiter.hpp"
#include "mesh.hpp"
#include "remap.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::forest::Forest;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::NodeNeighborhoods;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::cell_volume;
using hydro::lagrangian::make_state;
using hydro::lagrangian::node_neighborhoods;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::StructuredMeshSpec;
using hydro::remap::CellGeometry;
using hydro::remap::Positions;
using hydro::remap::RemapStats;
using hydro::remap::cell_geometry;
using hydro::remap::least_squares_gradients;
using hydro::remap::positions;
using hydro::remap::remap;
using hydro::remap::swept_volumes;

namespace {

constexpr BoundaryType kSym = BoundaryType::Symmetry;
constexpr BoundaryType kOut = BoundaryType::Outflow;
const BoundarySet kClosedBox = {kSym, kSym, kSym, kSym, kSym, kSym};

// The box [0,3]x[0,1]x[0,0.5] on 3 x 2 x 2 trees, the tree at (0, 0, 1)
// refined to level 2 and balanced (as test_hanging.cpp): cells of levels 0-2,
// split faces and 5- to 8-node faces.
const StructuredMeshSpec kBox{3, 2, 2, 0.0, 3.0, 0.0, 1.0, 0.0, 0.5};

Mesh three_level_mesh() {
  Forest forest(3, 2, 2);
  forest.refine_tree(forest.tree_at(0, 0, 1), 2);
  forest.balance();
  return forest.mesh(kBox).mesh;
}

bool on_box_boundary(double x, double y, double z) {
  return x <= 0.0 || x >= 3.0 || y <= 0.0 || y >= 1.0 || z <= 0.0 || z >= 0.5;
}

// m with every node off the box's boundary displaced by `amount` times a
// smooth non-affine field (phase shifts the field): non-planar faces.
Mesh distorted(Mesh m, double amount, double phase = 0.0) {
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    if (on_box_boundary(x, y, z)) continue;
    m.node_x[p] += amount * 0.02 * std::sin(2.0 * y + 3.0 * z + phase);
    m.node_y[p] += amount * 0.01 * std::cos(x + 5.0 * z + phase);
    m.node_z[p] += amount * 0.005 * std::sin(x * y + phase);
  }
  return m;
}

std::vector<double> volumes(const Mesh& m) {
  const auto faces = cell_face_vectors(m);
  std::vector<double> v(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) v[c] = cell_volume(m, c, faces);
  return v;
}

HydroState state_on(Mesh m, const std::vector<double>& rho, const std::vector<Vec3>& u,
                    const std::vector<double>& eps) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> vx(n), vy(n), vz(n);
  for (std::size_t c = 0; c < n; ++c) {
    vx[c] = u[c][0];
    vy[c] = u[c][1];
    vz[c] = u[c][2];
  }
  return make_state(std::move(m), rho, vx, vy, vz, eps);
}

HydroState uniform_state(Mesh m, double rho, const Vec3& u, double eps) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  return state_on(std::move(m), std::vector<double>(n, rho), std::vector<Vec3>(n, u),
                  std::vector<double>(n, eps));
}

struct Totals {
  double mass = 0.0;
  Vec3 momentum = {0.0, 0.0, 0.0};
  double energy = 0.0;
};
Totals totals(const HydroState& s) {
  Totals t;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    t.mass += s.mass[c];
    t.momentum[0] += s.mass[c] * s.vel_x[c];
    t.momentum[1] += s.mass[c] * s.vel_y[c];
    t.momentum[2] += s.mass[c] * s.vel_z[c];
    t.energy += s.mass[c] * s.total_energy[c];
  }
  return t;
}

double internal_energy(const HydroState& s, Index c) {
  return s.total_energy[c] -
         0.5 * (s.vel_x[c] * s.vel_x[c] + s.vel_y[c] * s.vel_y[c] + s.vel_z[c] * s.vel_z[c]);
}

// A discontinuous, moving state on the three-level box: a Sod-like jump at x
// = 1.4 with a shear flow, so that every quantity varies.
HydroState jump_state(Mesh m) {
  const CellGeometry g = cell_geometry(m);
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), eps(n);
  std::vector<Vec3> u(n);
  for (std::size_t c = 0; c < n; ++c) {
    const Vec3& x = g.centroid[c];
    const bool left = x[0] < 1.4;
    rho[c] = left ? 1.0 + 0.2 * x[1] : 0.125;
    eps[c] = left ? 2.5 : 2.0 + 0.5 * x[2];
    u[c] = {left ? 0.3 : -0.1, 0.2 * std::sin(x[0]), 0.1 * x[1]};
  }
  return state_on(std::move(m), rho, u, eps);
}

// A state oscillating on the scale of the cells (local extrema everywhere),
// its velocities times speed and its internal energies times heat.
HydroState wavy_state(Mesh m, double speed = 1.0, double heat = 1.0) {
  const CellGeometry g = cell_geometry(m);
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), eps(n);
  std::vector<Vec3> u(n);
  for (std::size_t c = 0; c < n; ++c) {
    const Vec3& x = g.centroid[c];
    rho[c] = 1.0 + 0.6 * std::sin(13.0 * x[0] + 7.0 * x[1] + 29.0 * x[2]);
    eps[c] = 2.0 + 1.5 * std::cos(11.0 * x[0] - 9.0 * x[1] + 17.0 * x[2]);
    u[c] = {0.8 * std::sin(17.0 * x[1] + 5.0 * x[2]), 0.5 * std::cos(9.0 * x[0]), 0.3 * std::sin(21.0 * x[0] * x[1])};
    eps[c] *= heat;
    for (double& v : u[c]) v *= speed;
  }
  return state_on(std::move(m), rho, u, eps);
}

}  // namespace

TEST_CASE("remap: a face moved along x sweeps its prism, whatever the shear", "[remap]") {
  // One unit cube; its +x face (a boundary face, owned by the cell) moves
  // by (0.1, 0.05, 0.02): each of its four triangles sweeps 1/4 of 0.1.
  StructuredMeshSpec spec{1, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  const Mesh m = hydro::mesh::generate_structured_mesh(spec);
  Positions to = positions(m);
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (m.node_x[p] == 1.0) {
      to.x[p] += 0.1;
      to.y[p] += 0.05;
      to.z[p] += 0.02;
    }
  }
  const auto swept = swept_volumes(m, to);
  for (Index f = 0; f < m.num_faces(); ++f) {
    const bool moved = m.face_boundary[f] == 1;  // +x
    for (Index k = m.face_node_offset[f]; k < m.face_node_offset[f + 1]; ++k) {
      if (moved) CHECK_THAT(swept[k], WithinRel(0.025, 1e-13));
      if (m.face_boundary[f] == 0) CHECK(swept[k] == 0.0);  // -x, not moved
    }
  }
  // The cell's change of volume: its faces' swept volumes.
  double total = 0.0;
  for (const double v : swept) total += v;
  const Mesh moved = [&] {
    Mesh n = m;
    n.node_x = to.x;
    n.node_y = to.y;
    n.node_z = to.z;
    return n;
  }();
  CHECK_THAT(total, WithinAbs(volumes(moved)[0] - volumes(m)[0], 1e-15));
}

TEST_CASE("remap: swept volumes sum to each cell's change of volume", "[remap]") {
  // Interior and boundary nodes moved (swept_volumes knows no walls), on the
  // three-level mesh with hanging nodes, from one distortion to another.
  const Mesh from = distorted(three_level_mesh(), 1.0);
  Mesh to_mesh = distorted(three_level_mesh(), 2.0, 0.7);
  for (Index p = 0; p < to_mesh.num_nodes(); ++p) {
    to_mesh.node_x[p] += 0.01 * std::sin(3.0 * to_mesh.node_y[p]);
    to_mesh.node_z[p] += 0.004 * std::cos(2.0 * to_mesh.node_x[p]);
  }
  const auto swept = swept_volumes(from, positions(to_mesh));
  const auto v0 = volumes(from), v1 = volumes(to_mesh);
  for (Index c = 0; c < from.num_cells(); ++c) {
    double change = 0.0;
    for (const Index f : from.cell_faces_of(c)) {
      double face = 0.0;
      for (Index k = from.face_node_offset[f]; k < from.face_node_offset[f + 1]; ++k) {
        face += swept[k];
      }
      change += from.face_owner[f] == c ? face : -face;
    }
    INFO("cell " << c);
    CHECK_THAT(change, WithinAbs(v1[c] - v0[c], 1e-14 * v0[c]));
  }
}

TEST_CASE("remap: a face none of whose nodes move sweeps exactly zero", "[remap]") {
  // Task 38: one node of the distorted three-level mesh moved. Every face
  // without it sweeps 0.0, not the round-off of the formula (a regrid's
  // preprocessing must not ask a cell it leaves alone to donate).
  const Mesh from = distorted(three_level_mesh(), 1.0);
  auto to = positions(from);
  Index moved = -1;
  for (Index p = 0; p < from.num_nodes() && moved < 0; ++p) {
    if (!on_box_boundary(from.node_x[p], from.node_y[p], from.node_z[p])) moved = p;
  }
  REQUIRE(moved >= 0);
  to.x[moved] += 0.01;
  const auto swept = swept_volumes(from, to);
  for (Index f = 0; f < from.num_faces(); ++f) {
    const auto fn = from.face_nodes_of(f);
    const bool touched = std::find(fn.begin(), fn.end(), moved) != fn.end();
    double total = 0.0;
    for (Index k = from.face_node_offset[f]; k < from.face_node_offset[f + 1]; ++k) {
      if (!touched) CHECK(swept[k] == 0.0);
      total += std::abs(swept[k]);
    }
    if (touched) CHECK(total > 0.0);
  }
}

TEST_CASE("remap: cell geometry, the volume and the volume centroid", "[remap]") {
  SECTION("the three-level mesh: the Lagrangian volume, and the box's moments") {
    const Mesh m = distorted(three_level_mesh(), 1.0);
    const CellGeometry g = cell_geometry(m);
    const auto v = volumes(m);
    double total = 0.0;
    Vec3 moment = {0.0, 0.0, 0.0};
    for (Index c = 0; c < m.num_cells(); ++c) {
      CHECK_THAT(g.volume[c], WithinRel(v[c], 1e-13));
      total += g.volume[c];
      for (int d = 0; d < 3; ++d) moment[d] += g.volume[c] * g.centroid[c][d];
    }
    // The boundary is the box's, so the moments are the box's.
    CHECK_THAT(total, WithinRel(1.5, 1e-14));
    CHECK_THAT(moment[0], WithinRel(1.5 * 1.5, 1e-14));
    CHECK_THAT(moment[1], WithinRel(1.5 * 0.5, 1e-14));
    CHECK_THAT(moment[2], WithinRel(1.5 * 0.25, 1e-14));
  }
  SECTION("an affine image of a cube: the image of its center") {
    StructuredMeshSpec spec{1, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
    Mesh m = hydro::mesh::generate_structured_mesh(spec);
    const auto map = [](double x, double y, double z) -> Vec3 {
      return {0.3 + 2.0 * x + 0.5 * y, -0.1 + 0.2 * x + 1.5 * y + 0.3 * z, 0.7 + 0.1 * y + 0.8 * z};
    };
    for (Index p = 0; p < m.num_nodes(); ++p) {
      const Vec3 x = map(m.node_x[p], m.node_y[p], m.node_z[p]);
      m.node_x[p] = x[0];
      m.node_y[p] = x[1];
      m.node_z[p] = x[2];
    }
    const CellGeometry g = cell_geometry(m);
    const Vec3 center = map(0.5, 0.5, 0.5);
    for (int d = 0; d < 3; ++d) CHECK_THAT(g.centroid[0][d], WithinAbs(center[d], 1e-15));
  }
}

TEST_CASE("remap: least-squares gradients are exact for a linear field", "[remap]") {
  const BoundarySet open = {kOut, kOut, kOut, kOut, kOut, kOut};
  SECTION("the distorted three-level mesh, no walls: every cell") {
    const Mesh m = distorted(three_level_mesh(), 1.0);
    const CellGeometry g = cell_geometry(m);
    const NodeNeighborhoods nbr = node_neighborhoods(m);
    const Vec3 grad = {0.7, -1.3, 2.1};
    std::vector<double> value(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) {
      value[c] = 4.0 + grad[0] * g.centroid[c][0] + grad[1] * g.centroid[c][1] +
                 grad[2] * g.centroid[c][2];
    }
    const auto result = least_squares_gradients(m, open, value, nbr);
    for (Index c = 0; c < m.num_cells(); ++c) {
      INFO("cell " << c);
      for (int d = 0; d < 3; ++d) CHECK_THAT(result[c][d], WithinAbs(grad[d], 1e-11));
    }
  }
  SECTION("the same with walls on the y and z sides, the gradient along x") {
    const Mesh m = distorted(three_level_mesh(), 1.0);
    const CellGeometry g = cell_geometry(m);
    std::vector<double> value(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) value[c] = 4.0 - 0.8 * g.centroid[c][0];
    const BoundarySet walls = {kOut, kOut, kSym, kSym, kSym, kSym};
    const auto result = least_squares_gradients(m, walls, value, node_neighborhoods(m));
    for (Index c = 0; c < m.num_cells(); ++c) {
      INFO("cell " << c);
      CHECK_THAT(result[c][0], WithinAbs(-0.8, 1e-11));
      CHECK_THAT(result[c][1], WithinAbs(0.0, 1e-11));
      CHECK_THAT(result[c][2], WithinAbs(0.0, 1e-11));
    }
  }
  SECTION("a one-cell slab between walls: in-plane exact, nothing across") {
    StructuredMeshSpec spec{6, 5, 1, 0.0, 1.2, 0.0, 1.0, 0.0, 0.05};
    Mesh m = hydro::mesh::generate_structured_mesh(spec);
    for (Index p = 0; p < m.num_nodes(); ++p) {
      const double x = m.node_x[p], y = m.node_y[p];
      if (x > 0.0 && x < 1.2 && y > 0.0 && y < 1.0) {
        m.node_x[p] += 0.03 * std::sin(5.0 * y);
        m.node_y[p] += 0.02 * std::cos(4.0 * x);
      }
    }
    const CellGeometry g = cell_geometry(m);
    std::vector<double> value(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) {
      value[c] = 1.0 - 0.4 * g.centroid[c][0] + 0.9 * g.centroid[c][1];
    }
    for (const BoundarySet& bcs : {open, BoundarySet{kOut, kOut, kOut, kOut, kSym, kSym}}) {
      const auto result = least_squares_gradients(m, bcs, value, node_neighborhoods(m));
      for (Index c = 0; c < m.num_cells(); ++c) {
        CHECK_THAT(result[c][0], WithinAbs(-0.4, 1e-12));
        CHECK_THAT(result[c][1], WithinAbs(0.9, 1e-12));
        CHECK_THAT(result[c][2], WithinAbs(0.0, 1e-12));
      }
    }
  }
}

TEST_CASE("remap: at symmetry walls the ghost images keep a 1D field's gradients 1D",
          "[remap]") {
  // A field nonlinear in x on Sod's 10 x 3 x 3 slab: with the walls'
  // images, every cell of an x column gets the column's gradient, along x;
  // without them (outflow sides), the cells at the walls get a transverse
  // part, the loss of 1D-ness the paper reports (Sec. 6.2).
  StructuredMeshSpec spec{10, 3, 3, 0.0, 1.0, 0.0, 0.3, 0.0, 0.3};
  const Mesh m = hydro::mesh::generate_structured_mesh(spec);
  const CellGeometry g = cell_geometry(m);
  std::vector<double> value(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) value[c] = std::exp(3.0 * g.centroid[c][0]);
  const NodeNeighborhoods nbr = node_neighborhoods(m);
  const auto with = least_squares_gradients(m, {kOut, kOut, kSym, kSym, kSym, kSym}, value, nbr);
  const auto without = least_squares_gradients(m, {kOut, kOut, kOut, kOut, kOut, kOut}, value, nbr);
  double transverse_without = 0.0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Index i = c % 10;  // the structured numbering: column i
    INFO("cell " << c);
    CHECK_THAT(with[c][0], WithinRel(with[i][0], 1e-13));
    CHECK_THAT(with[c][1], WithinAbs(0.0, 1e-12));
    CHECK_THAT(with[c][2], WithinAbs(0.0, 1e-12));
    transverse_without = std::max(transverse_without, std::abs(without[c][1]));
  }
  CHECK(transverse_without > 0.1);
}

TEST_CASE("remap: on a slab of mixed levels a 1D (2D) field's gradients stay 1D (2D)",
          "[remap]") {
  // Task 40b: a cell next to a coarser one saw that cell's centroid off its
  // own axes (its wall images further off), so a field curved along the slab
  // got a gradient across it, 4% of the one along it on the gate's Sod-AMR;
  // the children of a refined cell and the fluxes into finer cells then
  // parted the slab's layers. The fit leaves the coarser cells out: every
  // cell of a column gets the column's gradient, nothing across the slab.
  const auto columns = [](const CellGeometry& g, bool by_y) {
    std::vector<std::vector<Index>> groups;
    std::vector<Index> order(g.centroid.size());
    for (Index c = 0; c < static_cast<Index>(order.size()); ++c) order[c] = c;
    const auto key = [&](Index c) {
      return std::make_pair(std::round(g.centroid[c][0] * 1e9),
                            by_y ? std::round(g.centroid[c][1] * 1e9) : 0.0);
    };
    std::sort(order.begin(), order.end(), [&](Index a, Index b) { return key(a) < key(b); });
    for (std::size_t n = 0; n < order.size(); ++n) {
      if (n == 0 || key(order[n]) != key(order[n - 1])) groups.emplace_back();
      groups.back().push_back(order[n]);
    }
    return groups;
  };
  SECTION("Sod's slab, levels 0, 1 and 2 side by side") {
    // 6 x 1 x 1 trees, the fourth refined to level 2; balancing takes the
    // third and the fifth to level 1.
    Forest forest(6, 1, 1);
    forest.refine_tree(forest.tree_at(3, 0, 0), 2);
    forest.balance();
    const Mesh m = forest.mesh({6, 1, 1, 0.0, 1.2, 0.0, 0.2, 0.0, 0.2}).mesh;
    REQUIRE(*std::max_element(m.cell_level.begin(), m.cell_level.end()) == 2);
    const CellGeometry g = cell_geometry(m);
    std::vector<double> value(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) value[c] = std::exp(3.0 * g.centroid[c][0]);
    const auto grad =
        least_squares_gradients(m, {kOut, kOut, kSym, kSym, kSym, kSym}, value,
                                node_neighborhoods(m));
    for (const auto& column : columns(g, false)) {
      for (const Index c : column) {
        INFO("cell " << c << " at x = " << g.centroid[c][0] << ", level " << m.cell_level[c]);
        CHECK_THAT(grad[c][0], WithinRel(grad[column[0]][0], 1e-13));
        CHECK(std::abs(grad[c][1]) <= 1e-13 * grad[c][0]);
        CHECK(std::abs(grad[c][2]) <= 1e-13 * grad[c][0]);
      }
    }
  }
  SECTION("Sedov's slab, levels 0, 1 and 2 in the plane") {
    Forest forest(3, 3, 1);
    forest.refine_tree(forest.tree_at(1, 1, 0), 2);
    forest.balance();
    const Mesh m = forest.mesh({3, 3, 1, 0.0, 1.2, 0.0, 1.2, 0.0, 0.4}).mesh;
    const CellGeometry g = cell_geometry(m);
    std::vector<double> value(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) {
      const Vec3& x = g.centroid[c];
      value[c] = std::exp(2.0 * x[0] - x[1]) + 3.0 * x[0] * x[1];
    }
    const auto grad = least_squares_gradients(m, {kOut, kOut, kOut, kOut, kSym, kSym}, value,
                                              node_neighborhoods(m));
    for (const auto& column : columns(g, true)) {
      for (const Index c : column) {
        INFO("cell " << c << " at (" << g.centroid[c][0] << ", " << g.centroid[c][1]
                     << "), level " << m.cell_level[c]);
        const double scale = std::hypot(grad[c][0], grad[c][1]);
        CHECK_THAT(grad[c][0], WithinAbs(grad[column[0]][0], 1e-13 * scale));
        CHECK_THAT(grad[c][1], WithinAbs(grad[column[0]][1], 1e-13 * scale));
        CHECK(std::abs(grad[c][2]) <= 1e-13 * scale);
      }
    }
  }
}

TEST_CASE("remap: a uniform state is unchanged by a remap", "[remap]") {
  const Mesh reference = three_level_mesh();
  const NodeNeighborhoods nbr = node_neighborhoods(reference);
  const Vec3 u = {0.3, -0.2, 0.1};
  for (const int order : {1, 2}) {
    for (const BoundarySet& bcs : {kClosedBox, BoundarySet{kOut, kOut, kSym, kSym, kOut, kOut}}) {
      HydroState s = uniform_state(distorted(reference, 1.0), 1.7, u, 2.4);
      const RemapStats stats = remap(s, positions(reference), bcs, order, nbr);
      CHECK(stats.substeps == 1);
      CHECK(s.mesh.node_x == reference.node_x);
      CHECK(s.mesh.node_y == reference.node_y);
      CHECK(s.mesh.node_z == reference.node_z);
      const auto v = volumes(s.mesh);
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        INFO("order " << order << ", cell " << c);
        CHECK_THAT(s.mass[c] / v[c], WithinRel(1.7, 1e-13));
        CHECK_THAT(s.vel_x[c], WithinAbs(u[0], 1e-14));
        CHECK_THAT(s.vel_y[c], WithinAbs(u[1], 1e-14));
        CHECK_THAT(s.vel_z[c], WithinAbs(u[2], 1e-14));
        CHECK_THAT(internal_energy(s, c), WithinRel(2.4, 1e-13));
      }
    }
  }
}

TEST_CASE("remap: mass, momentum and total energy are conserved", "[remap]") {
  // A jump in a closed box; and a state oscillating on the cell scale, moved
  // further, with outflow sides (their nodes stay put, so nothing leaves):
  // without the walls' ghost cells, the second order needs the FCR there,
  // moving and at rest.
  const Mesh reference = three_level_mesh();
  const NodeNeighborhoods nbr = node_neighborhoods(reference);
  for (const int order : {1, 2}) {
    for (const auto& [wavy, speed, heat] :
         {std::tuple{false, 1.0, 1.0}, {true, 1.0, 1.0}, {true, 0.0, 1.0}, {true, 1.0, 0.03}}) {
      const bool moving = speed > 0.0;
      HydroState s = wavy ? wavy_state(distorted(reference, 3.0), speed, heat)
                          : jump_state(distorted(reference, 1.0));
      const BoundarySet bcs = wavy ? BoundarySet{kOut, kOut, kOut, kOut, kOut, kOut} : kClosedBox;
      // The old values the FCR bounds come from.
      const CellGeometry g0 = cell_geometry(s.mesh);
      std::vector<double> rho0(s.mesh.num_cells()), e0(s.mesh.num_cells());
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        rho0[c] = s.mass[c] / g0.volume[c];
        e0[c] = s.mass[c] * internal_energy(s, c) / g0.volume[c];
      }
      const Totals before = totals(s);
      const RemapStats stats = remap(s, positions(reference), bcs, order, nbr);
      const Totals after = totals(s);
      INFO("order " << order << (wavy ? ", wavy" : ", jump") << (moving ? "" : " at rest")
                    << (heat < 1.0 ? ", cold" : ""));
      CHECK_THAT(after.mass, WithinRel(before.mass, 1e-14));
      for (int d = 0; d < 3; ++d) {
        CHECK_THAT(after.momentum[d], WithinAbs(before.momentum[d], 1e-14 * before.mass));
      }
      CHECK_THAT(after.energy, WithinRel(before.energy, 1e-14));
      if (order != 2) continue;
      // Cold, the kinetic energy the momentum projection loses (H, Eq. 17)
      // breaks Eq. 18's lower bound by itself in places: the FCR cuts the
      // mass and momentum corrections there.
      if (heat < 1.0) {
        CHECK(stats.limited_faces > 0);
        CHECK(stats.energy_limited_cells > 0);
      }
      CHECK(stats.zeroed_cells == 0);
      // The FCR bounds, to the round-off it allows (1e-12 of each bound in
      // the coefficients, 1e-11 in its check): density and the corrected
      // internal energy per unit volume within the old values' range over
      // C(P(c)), each substep's; so over the cells a move of that many
      // substeps reaches from c (the wavy moves take 2). Above, the bound is
      // on the internal energy remapped, E, not on E + H (H heats the cell
      // at first order too): the state shows it only at rest, where H = 0.
      const auto v = volumes(s.mesh);
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        std::vector<Index> reach = {c};
        for (int k = 0; k < stats.substeps; ++k) {
          std::vector<Index> next;
          for (const Index a : reach) next.insert(next.end(), nbr[a].begin(), nbr[a].end());
          reach = std::move(next);
        }
        double r_lo = rho0[c], r_hi = rho0[c], e_lo = e0[c], e_hi = e0[c];
        for (const Index n : reach) {
          r_lo = std::min(r_lo, rho0[n]);
          r_hi = std::max(r_hi, rho0[n]);
          e_lo = std::min(e_lo, e0[n]);
          e_hi = std::max(e_hi, e0[n]);
        }
        const double rho = s.mass[c] / v[c];
        const double e = s.mass[c] * internal_energy(s, c) / v[c];
        INFO("cell " << c);
        CHECK(rho >= r_lo - 2e-11 * r_hi);
        CHECK(rho <= r_hi * (1.0 + 2e-11));
        CHECK(e >= e_lo - 2e-11 * e_hi);
        if (!moving) CHECK(e <= e_hi * (1.0 + 2e-11));
      }
    }
  }
}

TEST_CASE("remap: the FCR moves a slab's columns apart by round-off only", "[remap]") {
  // Task 42 (decisions.md, "FCR"): a 1D state on 8 x 2 x 2 cubes in a closed
  // box, hot and near rest at the wall x = 0, moving away from it; the mesh
  // as a Lagrangian step leaves it (the nodes moved along x), remapped back.
  // The wall cells, pure donors, are the maximum of rho eps over their
  // stencil and the minimum of the kinetic energy (with their images), so
  // Barth-Jespersen keeps both reconstructions flat there, but not the
  // momentum's: their momentum correction carries no kinetic energy and
  // heats them by H, the kinetic energy the projection loses (Eq. 17). One
  // wall cell's internal energy is raised by a few ulps; each column of the
  // remapped state must stay together to round-off. With Eq. 18's upper
  // bound on E + H, the wall cells' coefficient was their round-off margin
  // over H's weak slope, and the next column's momentum took it.
  const StructuredMeshSpec spec{8, 2, 2, 0.0, 1.0, 0.0, 0.25, 0.0, 0.25};
  const Mesh reference = Forest(8, 2, 2).mesh(spec).mesh;
  const NodeNeighborhoods nbr = node_neighborhoods(reference);
  Mesh moved = reference;
  for (Index p = 0; p < moved.num_nodes(); ++p) {
    const double x = moved.node_x[p];
    if (x > 0.0 && x < 1.0) moved.node_x[p] += 0.01 * std::sin(3.141592653589793 * x);
  }
  const CellGeometry g = cell_geometry(moved);
  const auto n = static_cast<std::size_t>(moved.num_cells());
  std::vector<double> rho(n, 1.0), eps(n);
  std::vector<Vec3> u(n);
  for (std::size_t c = 0; c < n; ++c) {
    eps[c] = 2500.0 - 100.0 * g.centroid[c][0];
    u[c] = {0.05 * g.centroid[c][0], 0.0, 0.0};
  }
  HydroState s = state_on(moved, rho, u, eps);
  Index wall = 0;
  while (g.centroid[wall][0] > 0.125) ++wall;
  s.total_energy[wall] *= 1.0 + 1e-15;
  remap(s, positions(reference), kClosedBox, 2, nbr);
  // Each column's cells (one centroid x): their largest relative spread.
  const CellGeometry g1 = cell_geometry(s.mesh);
  double speed = 0.0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) speed = std::max(speed, std::abs(s.vel_x[c]));
  double density = 0.0, velocity = 0.0, energy = 0.0;
  for (Index a = 0; a < s.mesh.num_cells(); ++a) {
    for (Index b = 0; b < s.mesh.num_cells(); ++b) {
      if (std::abs(g1.centroid[a][0] - g1.centroid[b][0]) > 1e-9) continue;
      const double ra = s.mass[a] / g1.volume[a], rb = s.mass[b] / g1.volume[b];
      density = std::max(density, std::abs(ra - rb) / ra);
      velocity = std::max(velocity, std::abs(s.vel_x[a] - s.vel_x[b]) / speed);
      energy = std::max(energy, std::abs(internal_energy(s, a) - internal_energy(s, b)) /
                                    internal_energy(s, a));
    }
  }
  INFO("columns apart: density " << density << ", v_x " << velocity << " of the largest, "
                                  << "internal energy " << energy);
  CHECK(density <= 1e-14);
  CHECK(velocity <= 1e-14);
  CHECK(energy <= 1e-14);
}

TEST_CASE("remap: a linear field, error O(delta) at first order and O(delta^2) at second",
          "[remap]") {
  // Uniform 10^3 cells of [0,1]^3, the Lagrangian mesh displaced by delta
  // times a smooth field (zero on the boundary), remapped back. The surrogate
  // prisms make the second order inexact (decisions.md, "Remap"); its error
  // must fall ~4x when delta halves, the first order's ~2x. Measured in the
  // cells at least two layers from the boundary, where neither the limiter
  // nor the FCR acts on a linear field.
  StructuredMeshSpec spec{10, 10, 10, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  const Mesh reference = hydro::mesh::generate_structured_mesh(spec);
  const NodeNeighborhoods nbr = node_neighborhoods(reference);
  const CellGeometry g_ref = cell_geometry(reference);
  const auto rho_exact = [](const Vec3& x) { return 2.0 + 0.5 * x[0] + 0.3 * x[1] - 0.2 * x[2]; };
  const double pi = 3.14159265358979323846;
  const auto error = [&](int order, double delta) {
    Mesh m = reference;
    for (Index p = 0; p < m.num_nodes(); ++p) {
      const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
      const double bump = std::sin(pi * x) * std::sin(pi * y) * std::sin(pi * z);
      m.node_x[p] += delta * bump * std::cos(2.0 * y + z);
      m.node_y[p] += delta * bump * std::sin(3.0 * z - x);
      m.node_z[p] += delta * bump * std::cos(x + 2.0 * y);
    }
    const CellGeometry g = cell_geometry(m);
    std::vector<double> rho(m.num_cells());
    for (Index c = 0; c < m.num_cells(); ++c) rho[c] = rho_exact(g.centroid[c]);
    const auto n = rho.size();
    HydroState s = state_on(m, rho, std::vector<Vec3>(n, Vec3{0.0, 0.0, 0.0}),
                            std::vector<double>(n, 1.5));
    const RemapStats stats = remap(s, positions(reference), kClosedBox, order, nbr);
    CHECK(stats.substeps == 1);  // else the two deltas take different paths
    double worst = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      const Vec3& x = g_ref.centroid[c];
      if (std::min({x[0], x[1], x[2], 1.0 - x[0], 1.0 - x[1], 1.0 - x[2]}) < 0.2) continue;
      worst = std::max(worst, std::abs(s.mass[c] / g_ref.volume[c] - rho_exact(x)));
    }
    return worst;
  };
  const double e1 = error(1, 0.01), e1h = error(1, 0.005);
  const double e2 = error(2, 0.01), e2h = error(2, 0.005);
  INFO("order 1: " << e1 << " -> " << e1h << "; order 2: " << e2 << " -> " << e2h);
  CHECK(e1 / e1h > 1.7);
  CHECK(e1 / e1h < 2.3);
  CHECK(e2 / e2h > 3.4);
  CHECK(e2 / e2h < 4.6);
  CHECK(e2 < 0.2 * e1);
}

TEST_CASE("remap: an outflow face loses what it sweeps out of the domain", "[remap]") {
  // Three unit cubes in x, outflow at x_max: the Lagrangian domain reaches
  // x = 3.1; remapped back, the last cell keeps density rho over volume 1.
  StructuredMeshSpec spec{3, 1, 1, 0.0, 3.0, 0.0, 1.0, 0.0, 1.0};
  const Mesh reference = hydro::mesh::generate_structured_mesh(spec);
  Mesh m = reference;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (m.node_x[p] == 3.0) m.node_x[p] = 3.1;
  }
  const BoundarySet bcs = {kSym, kOut, kSym, kSym, kSym, kSym};
  for (const int order : {1, 2}) {
    HydroState s = uniform_state(m, 0.8, {0.5, 0.0, 0.0}, 1.0);
    remap(s, positions(reference), bcs, order, node_neighborhoods(reference));
    CHECK_THAT(s.mass[0], WithinRel(0.8, 1e-14));
    CHECK_THAT(s.mass[1], WithinRel(0.8, 1e-14));
    CHECK_THAT(s.mass[2], WithinRel(0.8, 1e-14));
    CHECK_THAT(s.vel_x[2], WithinRel(0.5, 1e-14));
  }
}

TEST_CASE("remap: a move too large for the surrogate prisms is sub-stepped", "[remap]") {
  // Interior nodes of a uniform 6^3 box shifted by 0.45 of a cell in x: a
  // +x triangle sweeps ~0.45 h^3 / 4 against a tetrahedron of h^3 / 24.
  StructuredMeshSpec spec{6, 6, 6, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  const Mesh reference = hydro::mesh::generate_structured_mesh(spec);
  const NodeNeighborhoods nbr = node_neighborhoods(reference);
  Mesh m = reference;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    const bool interior = x > 0.0 && x < 1.0 && y > 0.0 && y < 1.0 && z > 0.0 && z < 1.0;
    if (interior) m.node_x[p] += 0.45 / 6.0 * std::sin(3.0 * y + z);
  }
  for (const int order : {1, 2}) {
    HydroState s = uniform_state(m, 1.1, {0.1, 0.2, -0.3}, 0.9);
    RemapStats stats = remap(s, positions(reference), kClosedBox, order, nbr);
    CHECK(stats.substeps > 1);
    const auto v = volumes(s.mesh);
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      CHECK_THAT(s.mass[c] / v[c], WithinRel(1.1, 1e-13));
    }
    HydroState j = jump_state(distorted(three_level_mesh(), 1.0));
    const Totals before = totals(j);
    // Four times the three-level distortion, from the undistorted mesh.
    const Mesh far = distorted(three_level_mesh(), 4.0);
    stats = remap(j, positions(far), kClosedBox, order, node_neighborhoods(j.mesh));
    CHECK(stats.substeps > 1);
    const Totals after = totals(j);
    CHECK_THAT(after.mass, WithinRel(before.mass, 1e-14));
    CHECK_THAT(after.energy, WithinRel(before.energy, 1e-14));
  }
}
