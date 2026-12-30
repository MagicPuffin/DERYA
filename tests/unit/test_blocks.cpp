// The multi-block forest (Task 47; forest::Block, decisions.md "v0.5
// setups"): blocks, each a brick of trees, glued in any orientation, their
// nodes and faces found across the glued sides through p4est's transforms.
// Two cubes glued in each of the 24 rotations against the brick of the same
// box; the three-block quarter disc, the eighth sphere's 2D analogue, with
// 3 trees around its junction edge.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <set>
#include <stdexcept>
#include <vector>

#include "amr.hpp"
#include "bc.hpp"
#include "block_layouts.hpp"
#include "eos.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "mesh_checks.hpp"
#include "scheme.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::eos::IdealGasEOS;
using hydro::forest::Block;
using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::forest::LatticePoint;
using hydro::forest::kRootLength;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::Limiter;
using hydro::lagrangian::Scheme;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::cell_volume;
using hydro::lagrangian::make_state;
using hydro::lagrangian::scheme_step;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::StructuredMeshSpec;
using hydro::test::Rotation;
using hydro::test::cube_rotations;
using hydro::test::quarter_disc;
using hydro::test::rotated_pair;

namespace {

constexpr BoundaryType kSym = BoundaryType::Symmetry;
const BoundarySet kClosed = {kSym, kSym, kSym, kSym, kSym, kSym};

// The brick rotated_pair makes in two blocks of n^3 trees.
StructuredMeshSpec brick_spec(int n) { return {2 * n, n, n, 0.0, 2.0, 0.0, 1.0, 0.0, 1.0}; }
constexpr int kN = 2;

// Leaves at levels 1 and 2 on both sides of x = 1 (where the pair's blocks
// meet), the rest at 0 before balance: sides split against finer cells,
// and edge-hanging nodes, on the glued side.
int near_the_glued_side(const Vec3& x) {
  const double dx = x[0] - 1.05, dy = x[1] - 0.3, dz = x[2] - 0.6;
  if (dx * dx + dy * dy + dz * dz < 0.06) return 2;
  return x[0] > 0.6 && x[0] < 1.4 && x[1] > 0.5 ? 1 : 0;
}

Vec3 position(const Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }

Vec3 centroid(const Mesh& m, Index c) {
  Vec3 x = {0.0, 0.0, 0.0};
  const auto nodes = m.cell_nodes_of(c);
  for (const Index p : nodes) {
    for (int d = 0; d < 3; ++d) x[d] += position(m, p)[d] / nodes.size();
  }
  return x;
}

double distance(const Vec3& a, const Vec3& b) {
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

// For each of n points of a, the index of b's point within 1e-12 of it, -1
// if none (points(i) the i-th point).
template <class PointsA, class PointsB>
std::vector<Index> match(Index na, const PointsA& a, Index nb, const PointsB& b) {
  std::vector<Index> to(na, -1);
  for (Index i = 0; i < na; ++i) {
    for (Index j = 0; j < nb; ++j) {
      if (distance(a(i), b(j)) < 1e-12) {
        to[i] = j;
        break;
      }
    }
  }
  return to;
}

std::vector<Index> match_cells(const Mesh& a, const Mesh& b) {
  return match(
      a.num_cells(), [&](Index c) { return centroid(a, c); }, b.num_cells(),
      [&](Index c) { return centroid(b, c); });
}

std::vector<Index> match_nodes(const Mesh& a, const Mesh& b) {
  return match(
      a.num_nodes(), [&](Index p) { return position(a, p); }, b.num_nodes(),
      [&](Index p) { return position(b, p); });
}

std::set<Vec3> node_set(const Mesh& m, Index c) {
  std::set<Vec3> s;
  for (const Index p : m.cell_nodes_of(c)) s.insert(position(m, p));
  return s;
}

Vec3 face_center(const Mesh& m, Index f) {
  Vec3 x = {0.0, 0.0, 0.0};
  const auto nodes = m.face_nodes_of(f);
  for (const Index p : nodes) {
    for (int d = 0; d < 3; ++d) x[d] += position(m, p)[d] / nodes.size();
  }
  return x;
}

// b is a valid mesh, and a with its cells, nodes and faces numbered another
// way: each cell of a has one of b at its centroid, with its nodes at the
// same points and as many faces, its level; the hanging nodes are the same
// points; each face of a has one of b at its center, with as many nodes,
// the same tag on the boundary.
void check_same_mesh(const ForestMesh& a, const ForestMesh& b) {
  const Mesh& ma = a.mesh;
  const Mesh& mb = b.mesh;
  hydro::test::check_face_consistency(mb);
  hydro::test::check_closed_cells(mb);
  REQUIRE(ma.num_cells() == mb.num_cells());
  REQUIRE(ma.num_nodes() == mb.num_nodes());
  REQUIRE(ma.num_faces() == mb.num_faces());
  const std::vector<Index> cell = match_cells(ma, mb);
  for (Index c = 0; c < ma.num_cells(); ++c) {
    INFO("cell " << c);
    REQUIRE(cell[c] >= 0);
    CHECK(node_set(ma, c) == node_set(mb, cell[c]));
    CHECK(ma.cell_faces_of(c).size() == mb.cell_faces_of(cell[c]).size());
    CHECK(a.cell_level[c] == b.cell_level[cell[c]]);
  }
  const std::vector<Index> node = match_nodes(ma, mb);
  for (Index p = 0; p < ma.num_nodes(); ++p) {
    INFO("node " << p);
    REQUIRE(node[p] >= 0);
    CHECK(a.node_hanging[p] == b.node_hanging[node[p]]);
  }
  const std::vector<Index> face = match(
      ma.num_faces(), [&](Index f) { return face_center(ma, f); }, mb.num_faces(),
      [&](Index f) { return face_center(mb, f); });
  for (Index f = 0; f < ma.num_faces(); ++f) {
    INFO("face " << f);
    REQUIRE(face[f] >= 0);
    CHECK(ma.face_nodes_of(f).size() == mb.face_nodes_of(face[f]).size());
    CHECK(ma.face_boundary[f] == mb.face_boundary[face[f]]);
  }
}

// The brick and the pair of n^3 trees per cube, refined by level_at and
// balanced.
Forest brick_forest(const std::function<int(const Vec3&)>& level_at, int n = kN) {
  const StructuredMeshSpec spec = brick_spec(n);
  Forest f(spec.nx, spec.ny, spec.nz);
  f.refine(spec, level_at);
  f.balance();
  return f;
}

ForestMesh brick_mesh(const std::function<int(const Vec3&)>& level_at) {
  return brick_forest(level_at).mesh(brick_spec(kN));
}

// The side of rotated_pair's second cube that r puts at x = 1, glued.
int glued_side(const Rotation& r) {
  for (int s = 0; s < 6; ++s) {
    if (r.axis[s / 2] == 0 && r.sign[s / 2] * (s % 2 == 0 ? -1 : 1) < 0) return s;
  }
  return -1;
}

Forest pair_forest(const Rotation& r, const std::function<int(const Vec3&)>& level_at,
                   int n = kN) {
  Forest f(rotated_pair(r, n));
  f.refine(level_at);
  f.balance();
  return f;
}

// A smooth state at each cell's centroid.
HydroState smooth_state(Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3 x = centroid(m, c);
    rho[c] = 1.0 + 0.3 * std::sin(2.0 * x[0] + x[1]) * std::cos(1.5 * x[2]);
    vx[c] = 0.2 * std::cos(x[0] - x[2]);
    vy[c] = -0.1 * std::sin(2.0 * x[1] + x[0]);
    vz[c] = 0.15 * std::sin(x[0] * x[1]);
    eps[c] = 2.0 + 0.5 * std::cos(0.9 * x[0] + 3.0 * x[2]);
  }
  return make_state(std::move(m), rho, vx, vy, vz, eps);
}

HydroState uniform_state(Mesh m, double rho, double eps) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  return make_state(std::move(m), std::vector<double>(n, rho), std::vector<double>(n, 0.0),
                    std::vector<double>(n, 0.0), std::vector<double>(n, 0.0),
                    std::vector<double>(n, eps));
}

// Every node not on a boundary face moved by a smooth function of its
// position (the same bits for the same point, on any mesh).
void distort(Mesh& m, double amplitude) {
  std::vector<bool> boundary(m.num_nodes(), false);
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] == hydro::mesh::kInteriorFace) continue;
    for (const Index p : m.face_nodes_of(f)) boundary[p] = true;
  }
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (boundary[p]) continue;
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    m.node_x[p] += amplitude * std::sin(2.0 * y + 3.0 * z + x);
    m.node_y[p] += amplitude * std::cos(x + 5.0 * z);
    m.node_z[p] += 0.5 * amplitude * std::sin(x * y + z);
  }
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

// b's state is a's, cells matched by cell (b's cell[c] is a's c) and nodes
// by node, within tol of each quantity's scale.
void check_same_state(const HydroState& a, const HydroState& b, const std::vector<Index>& cell,
                      const std::vector<Index>& node, double tol) {
  double speed = 0.0;
  for (Index c = 0; c < a.mesh.num_cells(); ++c) {
    speed = std::max(speed, std::hypot(a.vel_x[c], a.vel_y[c], a.vel_z[c]));
  }
  double mass = 0.0, velocity = 0.0, energy = 0.0, moved = 0.0;
  for (Index c = 0; c < a.mesh.num_cells(); ++c) {
    const Index d = cell[c];
    mass = std::max(mass, std::abs(b.mass[d] / a.mass[c] - 1.0));
    velocity = std::max({velocity, std::abs(b.vel_x[d] - a.vel_x[c]) / speed,
                         std::abs(b.vel_y[d] - a.vel_y[c]) / speed,
                         std::abs(b.vel_z[d] - a.vel_z[c]) / speed});
    energy = std::max(energy, std::abs(b.total_energy[d] / a.total_energy[c] - 1.0));
  }
  for (Index p = 0; p < a.mesh.num_nodes(); ++p) {
    moved = std::max(moved, distance(position(a.mesh, p), position(b.mesh, node[p])));
  }
  CHECK(mass < tol);
  CHECK(velocity < tol);
  CHECK(energy < tol);
  CHECK(moved < tol);
}

}  // namespace

TEST_CASE("blocks: the brick as one block keeps a brick's trees", "[blocks]") {
  // Forest(nx, ny, nz) is one block named 0 to 7: its trees are p4est's
  // brick's (tree_at), its lattice the brick's, every point its own
  // canonical one.
  const Forest brick(3, 2, 2);
  const Forest block(std::vector<Block>{Block{{3, 2, 2}}});
  CHECK(brick.num_blocks() == 1);
  CHECK(brick.block_origin(0) == 0);
  for (int k = 0; k < 2; ++k) {
    for (int j = 0; j < 2; ++j) {
      for (int i = 0; i < 3; ++i) CHECK(brick.tree_at(i, j, k) == block.tree_at(0, i, j, k));
    }
  }
  for (const LatticePoint& p : {LatticePoint{0, 0, 0}, LatticePoint{3 * kRootLength, 5, 7},
                                LatticePoint{kRootLength, 2 * kRootLength, kRootLength}}) {
    CHECK(brick.canonical(p) == p);
  }
  CHECK_THROWS_AS(brick.canonical({-1, 0, 0}), std::invalid_argument);
  CHECK_THROWS_AS(brick.canonical({4 * kRootLength, 0, 0}), std::invalid_argument);
  CHECK_THROWS_AS(brick.tree_at(1, 0, 0, 0), std::out_of_range);
}

TEST_CASE("blocks: two cubes glued in each of the 24 rotations are the brick", "[blocks]") {
  // The brick [0, 2] x [0, 1]^2 of 4 x 2 x 2 trees against rotated_pair's two
  // blocks: the same cells, nodes and faces, uniform and refined across the
  // glued side, where the second block meets the first by each of its sides
  // in each of their 4 orientations.
  const auto uniform = [](const Vec3&) { return 0; };
  const ForestMesh brick = brick_mesh(uniform);
  const Forest refined_brick = brick_forest(near_the_glued_side);
  const ForestMesh brick_refined = refined_brick.mesh(brick_spec(kN));
  REQUIRE(brick_refined.mesh.num_cells() > brick.mesh.num_cells());
  std::set<int> glued_sides;
  for (const Rotation& r : cube_rotations()) {
    INFO("rotation (" << r.axis[0] << r.axis[1] << r.axis[2] << ", " << r.sign[0] << r.sign[1]
                      << r.sign[2] << ")");
    const std::vector<Block> blocks = rotated_pair(r, kN);
    glued_sides.insert(glued_side(r));
    const Forest pair(blocks);
    CHECK(pair.num_blocks() == 2);
    CHECK(pair.num_trees() == 16);
    const ForestMesh uniform_pair = pair.mesh();
    check_same_mesh(brick, uniform_pair);
    const Forest refined = pair_forest(r, near_the_glued_side);
    const ForestMesh fm = refined.mesh();
    check_same_mesh(brick_refined, fm);
    // The nodes on x = 1 named in the first block, which has the lower
    // lattice; some hang there (the glued sides are split).
    Index on_glued = 0, hanging_on_glued = 0;
    for (Index p = 0; p < fm.mesh.num_nodes(); ++p) {
      CHECK(refined.canonical(fm.node_lattice[p]) == fm.node_lattice[p]);
      if (fm.mesh.node_x[p] != 1.0) continue;
      ++on_glued;
      hanging_on_glued += fm.node_hanging[p];
      CHECK(fm.node_lattice[p][0] == kN * kRootLength);
    }
    CHECK(on_glued > 9);
    CHECK(hanging_on_glued > 0);
    // p4est's own faces, those across the glued side included.
    const hydro::forest::FaceCounts got = refined.count_faces(), want = refined_brick.count_faces();
    CHECK(got.boundary == want.boundary);
    CHECK(got.conforming == want.conforming);
    CHECK(got.hanging == want.hanging);
  }
  CHECK(glued_sides.size() == 6);
}

TEST_CASE("blocks: the scheme on two glued cubes is the brick's, both orders", "[blocks]") {
  // A smooth flow, 30 steps, at each order, on the brick and on two cubes
  // glued in each rotation (uniform), and in one rotation per side of the
  // second cube at the glued face (refined across it): every cell's state
  // and node's position the brick's within 1e-10 of their scales (the sums
  // at a node or a cell taken in another order). Boundaries of every kind
  // but a piston, so each side's tag matters.
  const IdealGasEOS eos(1.4);
  const BoundarySet bcs = {BoundaryType::Outflow, kSym,
                           kSym,                  hydro::bc::pressure_boundary(1.2),
                           kSym,                  kSym};
  for (const bool refine : {false, true}) {
    const auto level_at = refine ? std::function<int(const Vec3&)>(near_the_glued_side)
                                 : std::function<int(const Vec3&)>([](const Vec3&) { return 0; });
    for (const int order : {1, 2}) {
      INFO((refine ? "refined" : "uniform") << ", order " << order);
      const auto run = [&](Mesh m) {
        HydroState s = smooth_state(std::move(m));
        std::vector<Vec3> previous;
        for (int step = 0; step < 30; ++step) {
          previous = scheme_step(s, bcs, eos, 0.002 * step, 0.002,
                                 Scheme{order, Limiter::SpV}, {}, previous);
        }
        return s;
      };
      const Mesh brick = brick_mesh(level_at).mesh;
      const HydroState expected = run(brick);
      std::set<int> sides_run;
      const std::vector<Rotation> all = cube_rotations();
      for (std::size_t i = 0; i < all.size(); ++i) {
        if (refine && !sides_run.insert(glued_side(all[i])).second) continue;
        INFO("rotation " << i);
        const Mesh pair = pair_forest(all[i], level_at).mesh().mesh;
        const std::vector<Index> cell = match_cells(brick, pair);
        const std::vector<Index> node = match_nodes(brick, pair);
        REQUIRE(std::count(cell.begin(), cell.end(), Index{-1}) == 0);
        REQUIRE(std::count(node.begin(), node.end(), Index{-1}) == 0);
        check_same_state(expected, run(pair), cell, node, 1e-10);
      }
    }
  }
}

TEST_CASE("blocks: a regrid across a rotated block face is the brick's", "[blocks]") {
  // 4^3 trees per cube at level 1, the nodes off the boundary distorted and
  // a smooth state; then a regrid that refines the first block's cells by
  // the glued side at y, z < 0.25 and coarsens the second's families by it
  // at y > 0.5, a level-1 tree between them (Alg. 2 and item 3 moving nodes
  // on it, Alg. 1 placing nodes on it), at order 2 with node velocities: on
  // the brick and on the pair, the same counts and, matched by centroid, the
  // same cells within 1e-12 and nodes within 1e-14.
  constexpr int n = 4;
  const auto level_one = [](const Vec3&) { return 1; };
  const auto flags = [](const Mesh& m) {
    std::vector<int> flag(m.num_cells(), 0);
    for (Index c = 0; c < m.num_cells(); ++c) {
      const Vec3 x = centroid(m, c);
      if (x[0] > 0.75 && x[0] < 1.0 && x[1] < 0.25 && x[2] < 0.25) flag[c] = 1;
      if (x[0] > 1.0 && x[0] < 1.25 && x[1] > 0.5) flag[c] = -1;
    }
    return flag;
  };
  const auto setup = [&](Forest f, ForestMesh fm) {
    Mesh m = std::move(fm.mesh);
    fm.mesh = Mesh{};
    distort(m, 0.02);
    HydroState s = smooth_state(std::move(m));
    std::vector<Vec3> v(s.mesh.num_nodes());
    for (Index p = 0; p < s.mesh.num_nodes(); ++p) {
      const Vec3 x = position(s.mesh, p);
      v[p] = {0.3 * x[0] - x[1], 0.2 * x[2], x[0] + 0.5 * x[1]};
    }
    const std::vector<int> flag = flags(s.mesh);
    hydro::amr::RegridStats stats =
        hydro::amr::regrid(f, fm, s, v, flag, kClosed, 2);
    struct Result {
      HydroState state;
      std::vector<Vec3> velocity;
      hydro::amr::RegridStats stats;
    };
    return Result{std::move(s), std::move(v), stats};
  };
  const Forest brick = brick_forest(level_one, n);
  const auto expected = setup(brick, brick.mesh(brick_spec(n)));
  CHECK(expected.stats.refined > 0);
  CHECK(expected.stats.coarsened > 0);
  CHECK(expected.stats.moved_nodes > 0);
  const std::vector<Rotation> all = cube_rotations();
  for (const std::size_t i : {std::size_t{0}, std::size_t{3}, std::size_t{10}, std::size_t{17}, std::size_t{22}}) {
    INFO("rotation " << i);
    Forest f = pair_forest(all[i], level_one, n);
    ForestMesh fm = f.mesh();
    const auto got = setup(f, std::move(fm));
    CHECK(got.stats.refined == expected.stats.refined);
    CHECK(got.stats.coarsened == expected.stats.coarsened);
    CHECK(got.stats.refused == expected.stats.refused);
    CHECK(got.stats.moved_nodes == expected.stats.moved_nodes);
    CHECK(got.stats.first_order == expected.stats.first_order);
    const Mesh& a = expected.state.mesh;
    const Mesh& b = got.state.mesh;
    REQUIRE(a.num_cells() == b.num_cells());
    REQUIRE(a.num_nodes() == b.num_nodes());
    const std::vector<Index> cell = match_cells(a, b);
    const std::vector<Index> node = match_nodes(a, b);
    REQUIRE(std::count(cell.begin(), cell.end(), Index{-1}) == 0);
    REQUIRE(std::count(node.begin(), node.end(), Index{-1}) == 0);
    check_same_state(expected.state, got.state, cell, node, 1e-12);
    double velocity = 0.0;
    for (Index p = 0; p < a.num_nodes(); ++p) {
      velocity = std::max(velocity, distance(expected.velocity[p], got.velocity[node[p]]));
    }
    CHECK(velocity < 1e-14);
  }
}

namespace {

// The quarter disc of these tests: n = 2, m = 3, r <= 1, a = 0.5.
constexpr int kDiscN = 2, kDiscM = 3;
constexpr double kDiscA = 0.5, kHeight = 0.1;

// Leaves around the junction edge at levels 2 and 1, before balance:
// cells of three levels on every block side, the junction among them.
int near_the_junction(const Vec3& x) {
  const double r = std::hypot(x[0] - kDiscA, x[1] - kDiscA);
  return r < 0.15 ? 2 : r < 0.35 ? 1 : 0;
}

ForestMesh disc_mesh(bool refine) {
  Forest f(quarter_disc(kDiscN, kDiscM));
  if (refine) f.refine(near_the_junction);
  f.balance();
  return f.mesh();
}

// The arc's side: the arc r = 1, the other boundaries planar.
const BoundarySet kDiscWalls = {kSym, kSym, kSym, kSym, kSym, kSym};
BoundarySet disc_pressure(double p) {
  BoundarySet b = kDiscWalls;
  b[1] = hydro::bc::pressure_boundary(p);
  return b;
}

// Whether node p is on a side two of the quarter disc's blocks share: the
// square's +x or +y side (block 0's lattice, which names it) or the sectors'
// side between them (block 1's +y).
bool on_glued_side(const Forest& f, const ForestMesh& fm, Index p) {
  const LatticePoint& l = fm.node_lattice[p];
  if (l[0] < f.block_origin(1)) return l[0] == kDiscN * kRootLength || l[1] == kDiscN * kRootLength;
  return l[0] < f.block_origin(2) && l[1] == kDiscN * kRootLength;
}

}  // namespace

TEST_CASE("blocks: the quarter disc, 3 trees around its junction, tagged sides", "[blocks]") {
  const Forest forest(quarter_disc(kDiscN, kDiscM));
  CHECK(forest.num_trees() == kDiscN * kDiscN + 2 * kDiscM * kDiscN);
  const ForestMesh fm = forest.mesh();
  const Mesh& m = fm.mesh;
  hydro::test::check_face_consistency(m);
  hydro::test::check_closed_cells(m);
  // Every lattice point once: the square's, the sectors', less their sides
  // (the junction on all three), on 2 planes.
  const Index n = kDiscN, k = kDiscM;
  CHECK(m.num_nodes() ==
        2 * ((n + 1) * (n + 1) + 2 * (k + 1) * (n + 1) - 2 * (n + 1) - (k + 1) + 1));
  CHECK(m.num_cells() == n * n + 2 * k * n);
  // The junction's nodes are 3 cells' corners each.
  for (const double z : {0.0, kHeight}) {
    Index cells = 0;
    for (Index c = 0; c < m.num_cells(); ++c) {
      for (const Index p : m.cell_nodes_of(c)) {
        cells += position(m, p) == Vec3{kDiscA, kDiscA, z};
      }
    }
    CHECK(cells == 3);
  }
  // The volume: the polygon of the arc's 2n chords (22.5 degrees each, n =
  // 2) and the planes x = 0 and y = 0, times the height.
  constexpr double kPi = 3.14159265358979323846;
  CHECK_THAT(total_volume(m), WithinRel(kHeight * n * std::sin(kPi / (4 * n)), 1e-14));
  const auto faces = cell_face_vectors(m);
  for (Index c = 0; c < m.num_cells(); ++c) CHECK(cell_volume(m, c, faces) > 0.0);
  // Each boundary face on its tag's surface.
  std::array<Index, 6> per_tag{};
  for (Index f = 0; f < m.num_faces(); ++f) {
    const int tag = m.face_boundary[f];
    if (tag == hydro::mesh::kInteriorFace) continue;
    ++per_tag[tag];
    INFO("face " << f << ", tag " << tag);
    for (const Index p : m.face_nodes_of(f)) {
      const Vec3 x = position(m, p);
      // On x = 0 to the round-off of cos(90 degrees).
      if (tag == 0) CHECK_THAT(x[0], WithinAbs(0.0, 1e-16));
      if (tag == 2) CHECK(x[1] == 0.0);
      if (tag == 1) CHECK_THAT(std::hypot(x[0], x[1]), WithinAbs(1.0, 1e-15));
      if (tag == 4) CHECK(x[2] == 0.0);
      if (tag == 5) CHECK(x[2] == kHeight);
    }
  }
  CHECK(per_tag == std::array<Index, 6>{n + k, 2 * n, n + k, 0, n * n + 2 * k * n,
                                        n * n + 2 * k * n});
}

TEST_CASE("blocks: a uniform state at rest stays at rest on the quarter disc, both orders",
          "[blocks]") {
  // Uniform and refined around the junction: at every node, those of the
  // glued sides and the junction's included, the forces sum to zero (a
  // pressure on the arc at the gas's), so nothing moves.
  const IdealGasEOS eos(1.4);
  const double rho = 1.0, eps = 2.5, pressure = 0.4 * rho * eps;
  for (const bool refine : {false, true}) {
    for (const int order : {1, 2}) {
      INFO((refine ? "refined" : "uniform") << ", order " << order);
      HydroState s = uniform_state(disc_mesh(refine).mesh, rho, eps);
      const Mesh initial = s.mesh;
      std::vector<Vec3> previous;
      for (int step = 0; step < 10; ++step) {
        previous = scheme_step(s, disc_pressure(pressure), eos, 0.0, 0.002,
                               Scheme{order, Limiter::SpV}, {}, previous);
      }
      double speed = 0.0, energy = 0.0, moved = 0.0;
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        speed = std::max(speed, std::hypot(s.vel_x[c], s.vel_y[c], s.vel_z[c]));
        energy = std::max(energy, std::abs(s.total_energy[c] - eps));
      }
      for (Index p = 0; p < s.mesh.num_nodes(); ++p) {
        moved = std::max(moved, distance(position(s.mesh, p), position(initial, p)));
      }
      CHECK(speed < 1e-14);
      CHECK(energy < 1e-13);
      CHECK(moved < 1e-15);
    }
  }
}

TEST_CASE("blocks: n_cp = dV_c/dx_p on the quarter disc (GCL)", "[blocks]") {
  // Refined around the junction, distorted: at every corner of every cell
  // with a node on a glued side, the corner vector is the volume's
  // gradient with respect to the node's position, so the volume a step's
  // node motion sweeps is the one the cell update sees.
  const Forest forest = [] {
    Forest f(quarter_disc(kDiscN, kDiscM));
    f.refine(near_the_junction);
    f.balance();
    return f;
  }();
  const ForestMesh fm = forest.mesh();
  Mesh m = fm.mesh;
  distort(m, 0.01);
  const double h = 1e-6;
  const auto faces = cell_face_vectors(m);
  Index checked = 0, hanging = 0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    const auto nodes = m.cell_nodes_of(c);
    if (std::none_of(nodes.begin(), nodes.end(),
                     [&](Index p) { return on_glued_side(forest, fm, p); })) {
      continue;
    }
    const auto n = hydro::lagrangian::corner_vectors(m, c, faces);
    for (Index k = 0; k < nodes.size(); ++k) {
      const Index p = nodes[k];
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
      for (int d = 0; d < 3; ++d) CHECK_THAT(n[k][d], WithinAbs(grad[d], 1e-9));
    }
    ++checked;
    hanging += nodes.size() > 8;
  }
  CHECK(checked > 10);
  CHECK(hanging > 0);
}

TEST_CASE("blocks: forces balance at every interior node of the quarter disc, both orders",
          "[blocks]") {
  // Momentum conservation across the glued sides (Eq. 4): at every node on
  // no boundary face, those on the glued sides and the junction edge
  // included, the corner forces of its cells sum to zero.
  const IdealGasEOS eos(1.4);
  const Forest forest = [] {
    Forest f(quarter_disc(kDiscN, kDiscM));
    f.refine(near_the_junction);
    f.balance();
    return f;
  }();
  const ForestMesh fm = forest.mesh();
  Mesh m0 = fm.mesh;
  distort(m0, 0.01);
  const HydroState s = smooth_state(std::move(m0));
  const Mesh& m = s.mesh;
  std::vector<bool> on_boundary(m.num_nodes(), false);
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] == hydro::mesh::kInteriorFace) continue;
    for (const Index p : m.face_nodes_of(f)) on_boundary[p] = true;
  }
  const BoundarySet bcs = disc_pressure(1.0);
  const auto faces = cell_face_vectors(m);
  const auto thermo = hydro::lagrangian::cell_thermo(s, faces, eos);
  const auto V1 = hydro::lagrangian::nodal_velocities(s, faces, thermo, bcs);
  const auto Z1 = hydro::lagrangian::corner_impedances(s, faces, thermo, V1);
  const auto first = hydro::lagrangian::corner_forces(s, faces, thermo, Z1, V1);
  const auto second = hydro::lagrangian::second_order_fluxes(s, bcs, eos, Limiter::SpV).forces;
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
    Index glued = 0, glued_hanging = 0;
    for (Index p = 0; p < m.num_nodes(); ++p) {
      if (on_boundary[p]) continue;
      INFO("node " << p);
      for (int d = 0; d < 3; ++d) CHECK_THAT(sum[p][d], WithinAbs(0.0, 1e-13 * scale));
      glued += on_glued_side(forest, fm, p);
      glued_hanging += on_glued_side(forest, fm, p) && fm.node_hanging[p];
    }
    CHECK(glued > 0);
    CHECK(glued_hanging > 0);
  }
}

TEST_CASE("blocks: the closed quarter disc conserves mass, volume and energy, both orders",
          "[blocks]") {
  // Walls all round (the arc's nodes held by its faces' and the z walls'
  // normals): 50 steps of a smooth flow across the glued sides.
  const IdealGasEOS eos(1.4);
  for (const int order : {1, 2}) {
    INFO("order " << order);
    Mesh m = disc_mesh(true).mesh;
    distort(m, 0.01);
    HydroState s = smooth_state(std::move(m));
    const auto vx0 = s.vel_x;
    const auto mass0 = s.mass;
    const double e0 = total_energy(s);
    const double v0 = total_volume(s.mesh);
    std::vector<Vec3> previous;
    for (int step = 0; step < 50; ++step) {
      previous = scheme_step(s, kDiscWalls, eos, 0.0, 5e-4, Scheme{order, Limiter::SpV}, {},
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

TEST_CASE("blocks: what cannot be a forest of blocks throws", "[blocks]") {
  CHECK_THROWS_AS(Forest(std::vector<Block>{}), std::invalid_argument);
  CHECK_THROWS_AS(Forest(std::vector<Block>{Block{{1, 0, 1}}}), std::invalid_argument);
  Block twice;
  twice.corners = {0, 1, 2, 3, 4, 5, 6, 6};
  CHECK_THROWS_AS(Forest(std::vector<Block>{twice}), std::invalid_argument);
  Block tagged;
  tagged.side_tag[2] = 6;
  CHECK_THROWS_AS(Forest(std::vector<Block>{tagged}), std::invalid_argument);
  // The sectors' trees around the arc not the square's along its side.
  std::vector<Block> disc = quarter_disc(2, 3);
  disc[1].trees[1] = 3;
  CHECK_THROWS_AS(Forest(disc), std::invalid_argument);
  // The pair with its second cube mirrored in y: its side at x = 1 has the
  // first's names the same way round.
  std::vector<Block> mirrored = rotated_pair(cube_rotations()[0], 1);
  for (int k = 0; k < 8; k += 4) {
    std::swap(mirrored[1].corners[k], mirrored[1].corners[k + 2]);
    std::swap(mirrored[1].corners[k + 1], mirrored[1].corners[k + 3]);
  }
  CHECK_THROWS_AS(Forest(mirrored), std::invalid_argument);
  // Three blocks on one side.
  std::vector<Block> three = rotated_pair(cube_rotations()[0], 1);
  three.push_back(three[1]);
  CHECK_THROWS_AS(Forest(three), std::invalid_argument);
  // mesh(spec) and refine(spec) are a one-block forest's.
  const Forest pair(rotated_pair(cube_rotations()[0], 1));
  CHECK_THROWS_AS(pair.mesh({2, 1, 1}), std::invalid_argument);
}
