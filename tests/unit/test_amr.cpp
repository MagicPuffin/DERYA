// Regridding a Lagrangian forest mesh (Task 37; paper Sec. 5.1-5.2): node
// placement and preprocessing (Algs. 1-2), guarded coarsening and the AMR
// remap (amr::regrid).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

#include "amr.hpp"
#include "bc.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "remap.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::amr::RegridStats;
using hydro::amr::cell_is_valid;
using hydro::amr::regrid;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::forest::LatticePoint;
using hydro::forest::kRootLength;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::cell_volume;
using hydro::lagrangian::make_state;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::StructuredMeshSpec;
using hydro::remap::positions;

namespace {

constexpr BoundaryType kSym = BoundaryType::Symmetry;
const BoundarySet kClosedBox = {kSym, kSym, kSym, kSym, kSym, kSym};

// The box [0,3]x[0,1]x[0,0.5] on 3 x 2 x 2 trees.
const StructuredMeshSpec kBox{3, 2, 2, 0.0, 3.0, 0.0, 1.0, 0.0, 0.5};

// A forest, its topology (Forest::mesh) and a state on its mesh.
struct Setup {
  Forest forest;
  ForestMesh topology;
  HydroState state;
};

// Moves every node off the box's boundary by a smooth non-affine
// perturbation, hanging nodes included (off their edges' midpoints): a
// Lagrangian mesh, non-planar faces, no two cells alike.
void distort(Mesh& m) {
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    const bool interior = x > 0.0 && x < 3.0 && y > 0.0 && y < 1.0 && z > 0.0 && z < 0.5;
    if (!interior) continue;
    m.node_x[p] += 0.02 * std::sin(2.0 * y + 3.0 * z);
    m.node_y[p] += 0.01 * std::cos(x + 5.0 * z);
    m.node_z[p] += 0.005 * std::sin(x * y);
  }
}

HydroState uniform_state(Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  return make_state(std::move(m), std::vector<double>(n, 1.3), std::vector<double>(n, 0.4),
                    std::vector<double>(n, -0.2), std::vector<double>(n, 0.1),
                    std::vector<double>(n, 2.5));
}

// A smooth state of position: the second-order remap has gradients to use.
HydroState smooth_state(Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
    Vec3 x = {0.0, 0.0, 0.0};
    const auto nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      x[0] += m.node_x[p] / nodes.size();
      x[1] += m.node_y[p] / nodes.size();
      x[2] += m.node_z[p] / nodes.size();
    }
    rho[c] = 1.0 + 0.4 * std::sin(1.3 * x[0] + 2.0 * x[1]);
    vx[c] = 0.3 * std::cos(x[0] - x[2]);
    vy[c] = -0.2 * std::sin(2.0 * x[1]);
    vz[c] = 0.1 * x[0];
    eps[c] = 2.0 + std::cos(0.9 * x[0] + 4.0 * x[2]);
  }
  return make_state(std::move(m), rho, vx, vy, vz, eps);
}

// Forest on kBox, refined by `refine` (may be empty) and balanced, its mesh
// distorted, the state made by `state`.
Setup make_setup(const std::function<void(Forest&)>& refine,
                 const std::function<HydroState(Mesh)>& state) {
  Forest forest(kBox.nx, kBox.ny, kBox.nz);
  if (refine) {
    refine(forest);
    forest.balance();
  }
  ForestMesh topology = forest.mesh(kBox);
  Mesh m = std::move(topology.mesh);
  topology.mesh = Mesh{};
  distort(m);
  return {std::move(forest), std::move(topology), state(std::move(m))};
}

// The tree (0, 0, 1) to level 2, balanced: cells of levels 0, 1 and 2, faces
// split against finer cells and edge-hanging nodes.
void three_levels(Forest& f) { f.refine_tree(f.tree_at(0, 0, 1), 2); }

// Whether the octant of cell c lies inside the box of lattice points [lo, hi).
bool octant_in(const ForestMesh& t, Index c, const LatticePoint& lo, const LatticePoint& hi) {
  for (int d = 0; d < 3; ++d) {
    if (t.cell_origin[c][d] < lo[d] || t.cell_origin[c][d] >= hi[d]) return false;
  }
  return true;
}

// The flags of a mixed regrid of the three-level mesh: the level-2 family of
// tree (0, 0, 1)'s first level-1 octant coarsened, every level-1 cell
// outside that tree refined (most have edge-hanging nodes on unsplit faces,
// which the preprocessing moves), and tree (2, 1, 1) refined.
std::vector<int> mixed_flags(const ForestMesh& t) {
  const std::int64_t R = kRootLength;
  std::vector<int> flag(t.cell_level.size(), 0);
  for (std::size_t c = 0; c < flag.size(); ++c) {
    const auto i = static_cast<Index>(c);
    if (t.cell_level[c] == 2 && octant_in(t, i, {0, 0, R}, {R / 2, R / 2, R + R / 2})) flag[c] = -1;
    if (t.cell_level[c] == 1 && !octant_in(t, i, {0, 0, R}, {R, R, 2 * R})) flag[c] = 1;
    if (t.cell_level[c] == 0 && octant_in(t, i, {2 * R, R, R}, {3 * R, 2 * R, 2 * R})) flag[c] = 1;
  }
  return flag;
}

double total_volume(const Mesh& m) {
  const auto faces = cell_face_vectors(m);
  double v = 0.0;
  for (Index c = 0; c < m.num_cells(); ++c) v += cell_volume(m, c, faces);
  return v;
}

// Mass, momentum and total energy of a state.
std::array<double, 5> totals(const HydroState& s) {
  std::array<double, 5> t{};
  for (std::size_t c = 0; c < s.mass.size(); ++c) {
    t[0] += s.mass[c];
    t[1] += s.mass[c] * s.vel_x[c];
    t[2] += s.mass[c] * s.vel_y[c];
    t[3] += s.mass[c] * s.vel_z[c];
    t[4] += s.mass[c] * s.total_energy[c];
  }
  return t;
}

Vec3 linear_velocity(double x, double y, double z) {
  return {0.5 + 2.0 * x - y, 0.3 * z - 0.7, x + y + z};
}

std::vector<Vec3> linear_node_velocity(const Mesh& m) {
  std::vector<Vec3> v(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) v[p] = linear_velocity(m.node_x[p], m.node_y[p], m.node_z[p]);
  return v;
}

}  // namespace

TEST_CASE("amr: cell_is_valid on a cube, a tangled cell and a non-star cell", "[amr]") {
  Forest forest(1, 1, 1);
  Mesh m = forest.mesh({1, 1, 1}).mesh;
  CHECK(cell_is_valid(m, positions(m), 0));
  // Corner 7 pulled through the opposite corner: negative volume.
  auto x = positions(m);
  x.x[7] = x.y[7] = x.z[7] = -0.5;
  CHECK_FALSE(cell_is_valid(m, x, 0));
}

TEST_CASE("amr: a regrid that changes nothing touches nothing", "[amr]") {
  Setup s = make_setup(three_levels, smooth_state);
  const HydroState before = s.state;
  std::vector<Vec3> v;
  // Refining nothing; coarsening an incomplete family (one cell of 8).
  std::vector<int> flag(s.topology.cell_level.size(), 0);
  const auto first_fine = std::find(s.topology.cell_level.begin(), s.topology.cell_level.end(), 2);
  flag[first_fine - s.topology.cell_level.begin()] = -1;
  const RegridStats stats = regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, 2);
  CHECK(stats.refined == 0);
  CHECK(stats.coarsened == 0);
  CHECK(s.state.mass == before.mass);
  CHECK(s.state.mesh.node_x == before.mesh.node_x);
}

// The backlog's volume test: the new mesh has the old one's volume, and
// each new cell the volume of what it replaced. A uniform state shows the
// second: a cell whose volume differed from its mass's would change density.
TEST_CASE("amr: a regrid keeps the mesh volume and a uniform state", "[amr]") {
  for (const int order : {1, 2}) {
    Setup s = make_setup(three_levels, uniform_state);
    const double volume = total_volume(s.state.mesh);
    const auto before = totals(s.state);
    const Index cells = s.state.mesh.num_cells();
    std::vector<Vec3> v;
    const RegridStats stats =
        regrid(s.forest, s.topology, kBox, s.state, v, mixed_flags(s.topology), kClosedBox, order);
    CHECK(stats.coarsened == 1);
    CHECK(stats.refined > 10);
    CHECK(stats.moved_nodes > 0);  // edge-hanging nodes off their midpoints
    CHECK(stats.refused == 0);
    CHECK(stats.first_order == 0);
    CHECK(s.state.mesh.num_cells() == cells - 7 + 7 * stats.refined);
    CHECK_THAT(total_volume(s.state.mesh), WithinRel(volume, 1e-14));
    const auto faces = cell_face_vectors(s.state.mesh);
    double worst_rho = 0.0, worst_v = 0.0, worst_e = 0.0;
    for (Index c = 0; c < s.state.mesh.num_cells(); ++c) {
      const double rho = s.state.mass[c] / cell_volume(s.state.mesh, c, faces);
      worst_rho = std::max(worst_rho, std::abs(rho / 1.3 - 1.0));
      worst_v = std::max({worst_v, std::abs(s.state.vel_x[c] - 0.4), std::abs(s.state.vel_y[c] + 0.2),
                          std::abs(s.state.vel_z[c] - 0.1)});
      const double kinetic = 0.5 * (0.16 + 0.04 + 0.01);
      worst_e = std::max(worst_e, std::abs(s.state.total_energy[c] - 2.5 - kinetic));
    }
    CHECK(worst_rho < 1e-13);
    CHECK(worst_v < 1e-14);
    CHECK(worst_e < 1e-13);
    const auto after = totals(s.state);
    for (int q = 0; q < 5; ++q) CHECK_THAT(after[q], WithinRel(before[q], 1e-14));
  }
}

TEST_CASE("amr: a regrid conserves mass, momentum and total energy", "[amr]") {
  for (const int order : {1, 2}) {
    Setup s = make_setup(three_levels, smooth_state);
    const auto before = totals(s.state);
    std::vector<Vec3> v = linear_node_velocity(s.state.mesh);
    const RegridStats stats =
        regrid(s.forest, s.topology, kBox, s.state, v, mixed_flags(s.topology), kClosedBox, order);
    CHECK(stats.coarsened == 1);
    CHECK(stats.moved_nodes > 0);
    CHECK(v.size() == static_cast<std::size_t>(s.state.mesh.num_nodes()));
    const auto after = totals(s.state);
    for (int q = 0; q < 5; ++q) CHECK_THAT(after[q], WithinAbs(before[q], 1e-13 * std::abs(before[0])));
    // Positive internal energy everywhere.
    for (Index c = 0; c < s.state.mesh.num_cells(); ++c) {
      const double kinetic = 0.5 * (s.state.vel_x[c] * s.state.vel_x[c] +
                                    s.state.vel_y[c] * s.state.vel_y[c] +
                                    s.state.vel_z[c] * s.state.vel_z[c]);
      CHECK(s.state.total_energy[c] - kinetic > 0.0);
    }
  }
}

// Refining a tree of a mesh without hanging nodes moves no node (the
// neighbors' faces gain nodes at their edges' midpoints, and had none), and
// coarsening it again moves none either (Alg. 2 finds the children's nodes
// where Alg. 1 put them): the round trip gives back the mesh, bit for bit,
// and the state, to round-off, at both orders. New nodes take the mean of
// their parent's corners' V_p, so a linear field stays linear.
TEST_CASE("amr: refine then coarsen gives back the mesh and the state", "[amr]") {
  for (const int order : {1, 2}) {
    Setup s = make_setup(nullptr, smooth_state);
    const HydroState before = s.state;
    const std::vector<Vec3> v0 = linear_node_velocity(s.state.mesh);
    std::vector<Vec3> v = v0;
    const Index tree = s.forest.tree_at(1, 0, 1);
    std::vector<int> flag(s.topology.cell_level.size(), 0);
    flag[tree] = 1;  // one leaf per tree: leaf index = tree
    RegridStats stats = regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, order);
    CHECK(stats.refined == 1);
    CHECK(stats.moved_nodes == 0);
    CHECK(s.state.mesh.num_cells() == before.mesh.num_cells() + 7);
    for (Index p = 0; p < s.state.mesh.num_nodes(); ++p) {
      const Vec3 expected =
          linear_velocity(s.state.mesh.node_x[p], s.state.mesh.node_y[p], s.state.mesh.node_z[p]);
      for (int d = 0; d < 3; ++d) CHECK_THAT(v[p][d], WithinAbs(expected[d], 1e-14));
    }

    flag.assign(s.topology.cell_level.size(), 0);
    for (std::size_t c = 0; c < flag.size(); ++c) flag[c] = s.topology.cell_level[c] == 1 ? -1 : 0;
    stats = regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, order);
    CHECK(stats.coarsened == 1);
    CHECK(stats.moved_nodes == 0);
    REQUIRE(s.state.mesh.num_cells() == before.mesh.num_cells());
    CHECK(s.state.mesh.node_x == before.mesh.node_x);
    CHECK(s.state.mesh.node_y == before.mesh.node_y);
    CHECK(s.state.mesh.node_z == before.mesh.node_z);
    CHECK(s.state.mesh.cell_nodes == before.mesh.cell_nodes);
    CHECK(v == v0);
    for (Index c = 0; c < before.mesh.num_cells(); ++c) {
      CHECK_THAT(s.state.mass[c], WithinRel(before.mass[c], 1e-14));
      CHECK_THAT(s.state.vel_x[c], WithinAbs(before.vel_x[c], 1e-14));
      CHECK_THAT(s.state.vel_y[c], WithinAbs(before.vel_y[c], 1e-14));
      CHECK_THAT(s.state.vel_z[c], WithinAbs(before.vel_z[c], 1e-14));
      CHECK_THAT(s.state.total_energy[c], WithinRel(before.total_energy[c], 1e-14));
    }
  }
}

// Refinement at second order follows a linear density: each child gets the
// value at its centroid, where first order gives every child the parent's.
TEST_CASE("amr: second-order refinement follows the parent's gradient", "[amr]") {
  const auto linear = [](Mesh m) {
    const auto n = static_cast<std::size_t>(m.num_cells());
    std::vector<double> rho(n), zero(n, 0.0), eps(n, 1.0);
    const auto geom = hydro::remap::cell_geometry(m);
    for (std::size_t c = 0; c < n; ++c) rho[c] = 2.0 + 0.3 * geom.centroid[c][0];
    return make_state(std::move(m), rho, zero, zero, zero, eps);
  };
  for (const int order : {1, 2}) {
    Setup s = make_setup(nullptr, linear);
    const Index tree = s.forest.tree_at(1, 0, 0);
    std::vector<int> flag(s.topology.cell_level.size(), 0);
    flag[tree] = 1;
    std::vector<Vec3> v;
    const RegridStats stats = regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, order);
    CHECK(stats.first_order == 0);
    const auto geom = hydro::remap::cell_geometry(s.state.mesh);
    double lo = 1e300, hi = -1e300;
    for (Index c = 0; c < s.state.mesh.num_cells(); ++c) {
      if (s.topology.cell_level[c] != 1) continue;
      const double rho = s.state.mass[c] / geom.volume[c];
      lo = std::min(lo, rho);
      hi = std::max(hi, rho);
      // Barth-Jespersen keeps the x-gradient whole in this interior cell
      // (the neighbors on both sides in x carry the field's values).
      if (order == 2) CHECK_THAT(rho, WithinAbs(2.0 + 0.3 * geom.centroid[c][0], 1e-12));
    }
    if (order == 1) CHECK(hi - lo < 1e-14);
    if (order == 2) CHECK(hi - lo > 0.1);
  }
}

// Guarded coarsening: a family bent through 200 degrees, each child spanning
// 100 and valid, whose coarse cell (straight between its 8 corners) would be
// inverted. Its coarsening is refused and the mesh and state stay as they
// were.
TEST_CASE("amr: a coarsening that would tangle is refused", "[amr]") {
  Forest forest(1, 1, 1);
  forest.refine_tree(0, 1);
  const StructuredMeshSpec box{1, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  ForestMesh topology = forest.mesh(box);
  Mesh m = std::move(topology.mesh);
  topology.mesh = Mesh{};
  constexpr double kPi = 3.14159265358979323846;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    // (u, v, w) in [0, 1]^3: radius 1 + u, angle 200 v degrees, height w / 2.
    const double r = 1.0 + m.node_x[p], theta = 200.0 * kPi / 180.0 * m.node_y[p];
    m.node_z[p] *= 0.5;
    m.node_x[p] = r * std::cos(theta);
    m.node_y[p] = r * std::sin(theta);
  }
  const auto x = positions(m);
  for (Index c = 0; c < m.num_cells(); ++c) REQUIRE(cell_is_valid(m, x, c));
  HydroState s = smooth_state(std::move(m));
  const HydroState before = s;
  std::vector<Vec3> v;
  const RegridStats stats =
      regrid(forest, topology, box, s, v, std::vector<int>(8, -1), kClosedBox, 2);
  CHECK(stats.refused == 1);
  CHECK(stats.coarsened == 0);
  CHECK(forest.num_leaves() == 8);
  CHECK(s.mesh.num_cells() == 8);
  CHECK(s.mass == before.mass);
  CHECK(s.total_energy == before.total_energy);
  CHECK(s.mesh.node_x == before.mesh.node_x);
}

TEST_CASE("amr: bad arguments throw", "[amr]") {
  Setup s = make_setup(nullptr, uniform_state);
  std::vector<Vec3> v;
  const std::vector<int> flag(s.topology.cell_level.size(), 0);
  CHECK_THROWS_AS(regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, 3),
                  std::invalid_argument);
  CHECK_THROWS_AS(regrid(s.forest, s.topology, kBox, s.state, v, std::vector<int>(3, 0), kClosedBox, 2),
                  std::invalid_argument);
  std::vector<Vec3> wrong(5);
  CHECK_THROWS_AS(regrid(s.forest, s.topology, kBox, s.state, wrong, flag, kClosedBox, 2),
                  std::invalid_argument);
}

// Task 38: a cell refined in the same regrid as its finer neighbor. The
// neighbor's new children put nodes at quarter points of the cell's side,
// off its own refinement lattice; their parent places them.
TEST_CASE("amr: a cell and its finer neighbor refined in one regrid", "[amr]") {
  for (const int order : {1, 2}) {
    Setup s = make_setup(three_levels, uniform_state);
    const double volume = total_volume(s.state.mesh);
    const Index cells = s.state.mesh.num_cells();
    std::vector<int> flag(s.topology.cell_level.size(), 0);
    long flagged = 0;
    for (std::size_t c = 0; c < flag.size(); ++c) {
      if (s.topology.cell_level[c] < 2) {
        flag[c] = 1;
        ++flagged;
      }
    }
    std::vector<Vec3> v;
    const RegridStats stats = regrid(s.forest, s.topology, kBox, s.state, v, flag, kClosedBox, order);
    CHECK(stats.refined == flagged);
    CHECK(s.state.mesh.num_cells() == cells + 7 * flagged);
    CHECK_THAT(total_volume(s.state.mesh), WithinRel(volume, 1e-14));
    const auto faces = cell_face_vectors(s.state.mesh);
    for (Index c = 0; c < s.state.mesh.num_cells(); ++c) {
      CHECK_THAT(s.state.mass[c] / cell_volume(s.state.mesh, c, faces), WithinRel(1.3, 1e-13));
    }
  }
}

namespace {

// One tree refined once, its center node pushed along the diagonal by
// `shift` (of the tree's edge) in each direction: the child it is pushed
// into becomes a dart, as a Lagrangian flow can leave cells (Sedov's center),
// not star-shaped about its centroid, with positive volumes.
Mesh dented(Forest& forest, ForestMesh& topology, const StructuredMeshSpec& box, double shift) {
  topology = forest.mesh(box);
  Mesh m = std::move(topology.mesh);
  topology.mesh = Mesh{};
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (m.node_x[p] == 0.5 && m.node_y[p] == 0.5 && m.node_z[p] == 0.5) {
      m.node_x[p] += shift;
      m.node_y[p] += shift;
      m.node_z[p] += shift;
    }
  }
  return m;
}

}  // namespace

// Task 38: a cell the flow has left non-star. A regrid that would move one
// of its nodes (here Alg. 2, coarsening its family) is held: the flags
// around it dropped, nothing changed. A regrid elsewhere that leaves it as
// it was does not check it.
TEST_CASE("amr: a regrid is held off a non-star cell, which it otherwise leaves alone", "[amr]") {
  const StructuredMeshSpec unit{1, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  Forest forest(1, 1, 1);
  forest.refine_tree(0, 1);
  ForestMesh topology;
  HydroState s = uniform_state(dented(forest, topology, unit, 0.35));
  const auto x = positions(s.mesh);
  const auto faces = cell_face_vectors(s.mesh);
  int non_star = 0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    REQUIRE(cell_volume(s.mesh, c, faces) > 0.0);
    non_star += !cell_is_valid(s.mesh, x, c);
  }
  REQUIRE(non_star > 0);
  const HydroState before = s;
  std::vector<Vec3> v;
  RegridStats stats = regrid(forest, topology, unit, s, v, std::vector<int>(8, -1), kClosedBox, 2);
  CHECK(stats.held >= 1);
  CHECK(stats.coarsened == 0);
  CHECK(forest.num_leaves() == 8);
  CHECK(s.mass == before.mass);
  CHECK(s.mesh.node_x == before.mesh.node_x);

  // Two trees, the first refined and dented as above, the second refined
  // now: the dented children keep their nodes and positions, unchecked.
  const StructuredMeshSpec pair{2, 1, 1, 0.0, 2.0, 0.0, 1.0, 0.0, 1.0};
  Forest two(2, 1, 1);
  two.refine_tree(two.tree_at(0, 0, 0), 1);
  HydroState t = uniform_state(dented(two, topology, pair, 0.35));
  std::vector<int> flag(topology.cell_level.size(), 0);
  for (std::size_t c = 0; c < flag.size(); ++c) flag[c] = topology.cell_level[c] == 0 ? 1 : 0;
  const double volume = total_volume(t.mesh);
  stats = regrid(two, topology, pair, t, v, flag, kClosedBox, 2);
  CHECK(stats.refined == 1);
  CHECK(stats.held == 0);
  CHECK(stats.moved_nodes == 0);
  CHECK(t.mesh.num_cells() == 16);
  CHECK_THAT(total_volume(t.mesh), WithinRel(volume, 1e-14));
}
