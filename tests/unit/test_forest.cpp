#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include "forest.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "mesh_checks.hpp"

using hydro::forest::FaceCounts;
using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::mesh::generate_structured_mesh;
using hydro::mesh::Index;
using hydro::mesh::kInteriorFace;
using hydro::mesh::kNoCell;
using hydro::mesh::Mesh;
using hydro::mesh::MeshMapping;
using hydro::mesh::StructuredMeshSpec;
using hydro::mesh::structured_node_position;
using hydro::mesh::structured_position;
using hydro::mesh::Vec3;

namespace {

Vec3 position(const Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }

// Every node position of m, each with its count.
std::map<Vec3, int> node_positions(const Mesh& m) {
  std::map<Vec3, int> positions;
  for (Index p = 0; p < m.num_nodes(); ++p) ++positions[position(m, p)];
  return positions;
}

// Each cell's corner positions as a set, the cells as a multiset.
std::multiset<std::set<Vec3>> cell_corner_sets(const Mesh& m) {
  std::multiset<std::set<Vec3>> cells;
  for (Index c = 0; c < m.num_cells(); ++c) {
    std::set<Vec3> corners;
    for (const Index p : m.cell_nodes_of(c)) corners.insert(position(m, p));
    cells.insert(corners);
  }
  return cells;
}

// The forest mesh of spec against the structured generator's: the same
// nodes, bit for bit, and the same cells, as sets of corner positions; both
// valid meshes. Then the forest's own layout (Forest::mesh): each cell's
// corner k at the lattice point of its tree plus (k & 1, (k >> 1) & 1,
// k >> 2); nodes and faces numbered as a loop over the cells first reaches
// them, each face owned by the first cell to reach it; a boundary face's
// nodes on the side it is tagged with.
void check_forest_mesh(const StructuredMeshSpec& spec) {
  const Forest forest(spec.nx, spec.ny, spec.nz);
  const ForestMesh fm = forest.mesh(spec);
  const Mesh& m = fm.mesh;
  const Mesh s = generate_structured_mesh(spec);
  REQUIRE(m.num_cells() == s.num_cells());
  REQUIRE(m.num_nodes() == s.num_nodes());
  REQUIRE(m.num_faces() == s.num_faces());
  CHECK(node_positions(m) == node_positions(s));
  CHECK(node_positions(m).size() == static_cast<std::size_t>(m.num_nodes()));
  CHECK(cell_corner_sets(m) == cell_corner_sets(s));
  hydro::test::check_face_consistency(m);
  hydro::test::check_closed_cells(m);

  REQUIRE(fm.cell_tree.size() == static_cast<std::size_t>(m.num_cells()));
  REQUIRE(fm.cell_level.size() == static_cast<std::size_t>(m.num_cells()));
  std::map<std::int64_t, std::array<Index, 3>> brick;  // tree -> (i, j, k)
  for (Index k = 0; k < spec.nz; ++k) {
    for (Index j = 0; j < spec.ny; ++j) {
      for (Index i = 0; i < spec.nx; ++i) brick[forest.tree_at(i, j, k)] = {i, j, k};
    }
  }
  std::set<std::int64_t> trees;
  Index next_node = 0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    CHECK(fm.cell_level[c] == 0);
    trees.insert(fm.cell_tree[c]);
    const auto [i, j, k] = brick.at(fm.cell_tree[c]);
    REQUIRE(m.corners(c).size() == 8);
    for (Index corner = 0; corner < 8; ++corner) {
      const Index p = m.cell_nodes_of(c)[corner];
      CHECK(position(m, p) == structured_node_position(spec, i + (corner & 1),
                                                       j + ((corner >> 1) & 1),
                                                       k + (corner >> 2)));
      CHECK(p <= next_node);
      if (p == next_node) ++next_node;
    }
  }
  CHECK(trees.size() == static_cast<std::size_t>(m.num_cells()));

  Index next_face = 0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index f : m.cell_faces_of(c)) {
      CHECK(f <= next_face);
      if (f == next_face) {
        ++next_face;
        CHECK(m.face_owner[f] == c);
      }
    }
  }
  for (Index f = 0; f < m.num_faces(); ++f) {
    INFO("face " << f);
    if (m.face_neighbor[f] != kNoCell) {
      CHECK(m.face_owner[f] < m.face_neighbor[f]);
      CHECK(m.face_boundary[f] == kInteriorFace);
      continue;
    }
    const int side = m.face_boundary[f];
    REQUIRE(side >= 0);
    REQUIRE(side < hydro::mesh::kNumSides);
    // The side's lattice plane: i = 0 or i = nx, and so on.
    const Index n[3] = {spec.nx, spec.ny, spec.nz};
    for (const Index p : m.face_nodes_of(f)) {
      bool on_side = false;
      // Any lattice point of the side's plane.
      const int axis = side / 2;
      const Index at = side % 2 == 0 ? 0 : n[axis];
      for (Index u = 0; u <= n[(axis + 1) % 3] && !on_side; ++u) {
        for (Index v = 0; v <= n[(axis + 2) % 3] && !on_side; ++v) {
          std::array<Index, 3> l{};
          l[axis] = at;
          l[(axis + 1) % 3] = u;
          l[(axis + 2) % 3] = v;
          on_side = position(m, p) == structured_node_position(spec, l[0], l[1], l[2]);
        }
      }
      CHECK(on_side);
    }
  }
}

}  // namespace

// Task 33's smoke test: p4est and libsc build, link and run on one rank. A
// 3 x 2 x 1 brick, one corner tree refined to level 2, then 2:1 balanced.
// The counts below are worked out by hand from the geometry.
TEST_CASE("Forest: a 3 x 2 x 1 brick, one tree refined, balanced", "[forest]") {
  Forest forest(3, 2, 1);
  REQUIRE(forest.num_trees() == 6);
  REQUIRE(forest.num_leaves() == 6);

  // tree_at is a bijection onto the trees.
  std::set<std::int64_t> trees;
  for (int j = 0; j < 2; ++j) {
    for (int i = 0; i < 3; ++i) trees.insert(forest.tree_at(i, j, 0));
  }
  CHECK(trees == std::set<std::int64_t>{0, 1, 2, 3, 4, 5});

  // Level 0: 3 x 2 x 1 unit cubes. Boundary faces: 2 x 2 in x, 2 x 3 in y,
  // 2 x 6 in z. Interior: 2 x 2 across x, 3 across y.
  FaceCounts faces = forest.count_faces();
  CHECK(faces.boundary == 22);
  CHECK(faces.conforming == 7);
  CHECK(faces.hanging == 0);
  CHECK(forest.is_balanced());

  // Tree (0, 0, 0) to level 2: 64 leaves, the other 5 trees at level 0.
  forest.refine_tree(forest.tree_at(0, 0, 0), 2);
  CHECK(forest.num_leaves() == 69);
  CHECK(forest.leaves_per_level() == std::vector<std::int64_t>{5, 0, 64});
  CHECK_FALSE(forest.is_balanced());

  // Balance across faces, edges and corners refines the trees touching
  // (0, 0, 0) once: (1, 0, 0) and (0, 1, 0) by a face, (1, 1, 0) by an
  // edge. (2, 0, 0) and (2, 1, 0) stay at level 0.
  forest.balance();
  CHECK(forest.is_balanced());
  CHECK(forest.num_leaves() == 90);
  CHECK(forest.leaves_per_level() == std::vector<std::int64_t>{2, 24, 64});

  // Boundary leaf faces, per tree: (0,0,0) 4 sides x 16; (1,0,0) 3 x 4;
  // (0,1,0) 4 x 4; (1,1,0) 3 x 4; (2,0,0) and (2,1,0) 4 x 1 each.
  // Conforming: 3 x 4 x 4 x 3 inside (0,0,0), 12 inside each level-1 tree,
  // 4 + 4 between the level-1 trees, 1 between the level-0 ones.
  // Hanging: 4 + 4 level-1 faces against (0,0,0), 1 + 1 level-0 faces
  // against (1,0,0) and (1,1,0).
  faces = forest.count_faces();
  CHECK(faces.boundary == 64 + 12 + 16 + 12 + 4 + 4);
  CHECK(faces.conforming == 144 + 36 + 8 + 1);
  CHECK(faces.hanging == 10);
}

TEST_CASE("Forest: bad arguments throw", "[forest]") {
  CHECK_THROWS(Forest(0, 1, 1));
  Forest forest(2, 1, 1);
  CHECK_THROWS(forest.tree_at(2, 0, 0));
  CHECK_THROWS(forest.refine_tree(2, 1));
  CHECK_THROWS(forest.refine_tree(0, -1));
}

TEST_CASE("Forest::mesh: a brick of trees is the structured mesh, renumbered", "[forest]") {
  // Task 34. Odd counts, so the brick's space-filling curve leaves its
  // power-of-2 blocks, and a box whose node coordinates are all distinct.
  SECTION("uniform 3 x 2 x 2") {
    check_forest_mesh({3, 2, 2, -1.0, 2.0, 0.0, 0.5, 0.25, 1.0});
  }
  SECTION("graded in x, 5 x 3 x 1") {
    StructuredMeshSpec spec{5, 3, 1, 0.0, 1.0, 0.0, 0.3, 0.0, 0.1};
    spec.x_nodes = {0.0, 0.1, 0.15, 0.2, 0.6, 1.0};
    check_forest_mesh(spec);
  }
  SECTION("polar, a quarter annulus, 3 x 5 x 1") {
    StructuredMeshSpec spec{3, 5, 1, 0.9, 1.0, 0.0, 90.0, 0.0, 0.01};
    spec.mapping = MeshMapping::Polar;
    check_forest_mesh(spec);
  }
}

TEST_CASE("Forest::mesh: the cell order is p4est's", "[forest]") {
  // A 2 x 2 x 1 brick: p4est's trees follow the Morton curve, which here is
  // the lexicographic order, so the cells' first corners are (0,0,0),
  // (1,0,0), (0,1,0), (1,1,0); and the nodes of cell 0 come first, in
  // p4est's corner order.
  const StructuredMeshSpec spec{2, 2, 1, 0.0, 2.0, 0.0, 2.0, 0.0, 1.0};
  const Mesh m = Forest(2, 2, 1).mesh(spec).mesh;
  const std::array<Vec3, 4> first = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}}};
  for (Index c = 0; c < 4; ++c) CHECK(position(m, m.cell_nodes_of(c)[0]) == first[c]);
  for (Index k = 0; k < 8; ++k) {
    CHECK(m.cell_nodes_of(0)[k] == k);
    CHECK(position(m, k) == Vec3{double(k & 1), double((k >> 1) & 1), double(k >> 2)});
  }
}

TEST_CASE("Forest::mesh: what it cannot mesh throws", "[forest]") {
  const StructuredMeshSpec spec{2, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  Forest forest(2, 1, 1);
  // Not the brick's counts.
  CHECK_THROWS_AS(forest.mesh({3, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0}), std::invalid_argument);
  // An invalid box.
  StructuredMeshSpec graded = spec;
  graded.x_nodes = {0.0, 1.0};
  CHECK_THROWS_AS(forest.mesh(graded), std::invalid_argument);
  // A polar axis.
  StructuredMeshSpec axis{2, 1, 1, 0.0, 1.0, 0.0, 90.0, 0.0, 1.0};
  axis.mapping = MeshMapping::Polar;
  CHECK_THROWS_AS(forest.mesh(axis), std::invalid_argument);
  // A forest not 2:1 balanced: tree 0 at level 2 against tree 1 at 0.
  forest.refine_tree(0, 2);
  CHECK_THROWS_AS(forest.mesh(spec), std::invalid_argument);
  // Nor refine on another box.
  CHECK_THROWS_AS(forest.refine({3, 1, 1, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0},
                                [](const Vec3&) { return 1; }),
                  std::invalid_argument);
}

namespace {

// The invariants of a forest mesh with hanging nodes (Forest::mesh): a valid,
// closed mesh; every cell its octant's 8 corners first, then 0 to 18 hanging
// nodes, and 6 to 24 faces of 4 to 8 nodes; a node hangs exactly when it is
// past the 8 corners of some cell; no two nodes at one point; every cell of
// positive volume; on a Cartesian box, each cell the volume of its octant,
// 2^-3l of a base cell, and every node on the lattice of the finest level.
void check_hanging_mesh(const StructuredMeshSpec& spec, const ForestMesh& fm) {
  const Mesh& m = fm.mesh;
  hydro::test::check_face_consistency(m);
  hydro::test::check_closed_cells(m);
  CHECK(node_positions(m).size() == static_cast<std::size_t>(m.num_nodes()));
  REQUIRE(fm.node_hanging.size() == static_cast<std::size_t>(m.num_nodes()));
  REQUIRE(fm.cell_level.size() == static_cast<std::size_t>(m.num_cells()));
  std::vector<bool> past_corners(m.num_nodes(), false);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    const Index nodes = m.corners(c).size();
    CHECK(nodes >= 8);
    CHECK(nodes <= hydro::mesh::kMaxCellNodes);
    for (Index k = 8; k < nodes; ++k) past_corners[m.cell_nodes_of(c)[k]] = true;
    const Index faces = m.cell_faces_of(c).size();
    CHECK(faces >= 6);
    CHECK(faces <= 24);
  }
  for (Index p = 0; p < m.num_nodes(); ++p) {
    INFO("node " << p);
    CHECK(fm.node_hanging[p] == past_corners[p]);
  }
  for (Index f = 0; f < m.num_faces(); ++f) {
    INFO("face " << f);
    CHECK(m.face_nodes_of(f).size() >= 4);
    CHECK(m.face_nodes_of(f).size() <= 8);
  }
  const auto faces = hydro::lagrangian::cell_face_vectors(m);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    CHECK(hydro::lagrangian::cell_volume(m, c, faces) > 0.0);
  }
  if (spec.mapping != MeshMapping::Cartesian || !spec.x_nodes.empty()) return;
  const double dx = (spec.x_max - spec.x_min) / spec.nx;
  const double dy = (spec.y_max - spec.y_min) / spec.ny;
  const double dz = (spec.z_max - spec.z_min) / spec.nz;
  double total = 0.0;
  int finest = 0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    const double volume = hydro::lagrangian::cell_volume(m, c, faces);
    CHECK_THAT(volume, Catch::Matchers::WithinRel(dx * dy * dz / std::pow(8.0, fm.cell_level[c]),
                                                  1e-13));
    total += volume;
    finest = std::max(finest, fm.cell_level[c]);
  }
  CHECK_THAT(total, Catch::Matchers::WithinRel((spec.x_max - spec.x_min) *
                                                   (spec.y_max - spec.y_min) *
                                                   (spec.z_max - spec.z_min),
                                               1e-13));
  const double scale = std::ldexp(1.0, finest);
  for (Index p = 0; p < m.num_nodes(); ++p) {
    INFO("node " << p);
    const double u[3] = {(m.node_x[p] - spec.x_min) / dx * scale,
                         (m.node_y[p] - spec.y_min) / dy * scale,
                         (m.node_z[p] - spec.z_min) / dz * scale};
    for (const double v : u) CHECK(std::abs(v - std::round(v)) < 1e-9);
  }
}

}  // namespace

TEST_CASE("Forest::mesh: hanging nodes, the paper's Fig. 4", "[forest]") {
  // A 2 x 2 x 1 brick of unit cubes, tree (0, 0, 0) refined once (2:1
  // balanced as it is): 8 fine cells, then (1,0,0), (0,1,0), (1,1,0) in
  // p4est's order. Counted by hand:
  //   - nodes: 3 x 3 x 2 lattice points, 8 of them in the refined tree,
  //     whose 27 points are all nodes: 18 - 8 + 27 = 37. Hanging: the
  //     centers of its faces x = 1 and y = 1 and the 7 midpoints of their
  //     edges, 9;
  //   - (1,0,0) and (0,1,0): their face against the fine tree is 4 quads,
  //     the opposite face a quad, the 4 other sides 5 nodes each (an edge
  //     midpoint): 9 faces, 5 of 4 nodes and 4 of 5 (the paper's cells 1
  //     and 11), 8 + 4 + 1 = 13 nodes;
  //   - (1,1,0) touches the fine tree along the edge x = y = 1 only: its -x
  //     and -y faces have 5 nodes, 6 faces, 9 nodes;
  //   - faces: 12 between fine cells, 16 fine on the boundary, 8 fine
  //     against coarse; (1,0,0) and (0,1,0) 4 boundary faces each and the
  //     face between each and (1,1,0); (1,1,0) 4 boundary faces: 50.
  Forest forest(2, 2, 1);
  forest.refine_tree(forest.tree_at(0, 0, 0), 1);
  REQUIRE(forest.is_balanced());
  const StructuredMeshSpec spec{2, 2, 1, 0.0, 2.0, 0.0, 2.0, 0.0, 1.0};
  const ForestMesh fm = forest.mesh(spec);
  const Mesh& m = fm.mesh;
  check_hanging_mesh(spec, fm);
  REQUIRE(m.num_cells() == 11);
  CHECK(m.num_nodes() == 37);
  CHECK(m.num_faces() == 50);
  CHECK(std::count(fm.node_hanging.begin(), fm.node_hanging.end(), true) == 9);

  // Each cell's nodes, and its faces by node count.
  const auto face_sizes = [&](Index c) {
    std::map<Index, int> sizes;
    for (const Index f : m.cell_faces_of(c)) ++sizes[m.face_nodes_of(f).size()];
    return sizes;
  };
  for (Index c = 0; c < 8; ++c) {
    INFO("cell " << c);
    CHECK(fm.cell_level[c] == 1);
    CHECK(m.corners(c).size() == 8);
    CHECK(face_sizes(c) == std::map<Index, int>{{4, 6}});
  }
  const std::array<Vec3, 3> first = {{{1, 0, 0}, {0, 1, 0}, {1, 1, 0}}};
  for (Index c = 8; c < 11; ++c) {
    INFO("cell " << c);
    CHECK(fm.cell_level[c] == 0);
    CHECK(position(m, m.cell_nodes_of(c)[0]) == first[c - 8]);
  }
  CHECK(m.corners(8).size() == 13);
  CHECK(m.corners(9).size() == 13);
  CHECK(m.corners(10).size() == 9);
  CHECK(face_sizes(8) == std::map<Index, int>{{4, 5}, {5, 4}});
  CHECK(face_sizes(9) == std::map<Index, int>{{4, 5}, {5, 4}});
  CHECK(face_sizes(10) == std::map<Index, int>{{4, 4}, {5, 2}});

  // Cell (1,0,0): its -x side is 4 quads, each shared with a fine cell, in
  // the side's corner order, each starting at a corner of the octant; its
  // nodes past the corners are the 4 edge midpoints, in p4est's edge order
  // (y-edges 4 and 6, z-edges 8 and 10 of x = 1), then the face center.
  const std::array<Vec3, 5> expected_hanging = {
      {{1, 0.5, 0}, {1, 0.5, 1}, {1, 0, 0.5}, {1, 1, 0.5}, {1, 0.5, 0.5}}};
  for (Index k = 0; k < 5; ++k) {
    CHECK(position(m, m.cell_nodes_of(8)[8 + k]) == expected_hanging[k]);
  }
  Index split = 0;
  for (Index j = m.cell_face_offset[8]; j < m.cell_face_offset[9]; ++j) {
    if (m.cell_face_side[j] != 0) continue;
    INFO("cell face " << j);
    ++split;
    const Index f = m.cell_faces[j];
    CHECK(m.face_owner[f] < 8);
    CHECK(m.face_neighbor[f] == 8);
    CHECK(m.face_boundary[f] == kInteriorFace);
  }
  CHECK(split == 4);
}

TEST_CASE("Forest::mesh: a level-2 patch, balanced, on three boxes", "[forest]") {
  // 3 x 2 x 2 trees, a corner tree refined to level 2 and balanced: cells
  // of three levels, faces against finer cells and edge-hanging nodes on
  // faces between equal cells, at the box's corner, edges and faces.
  const auto build = [](const StructuredMeshSpec& spec) {
    Forest forest(spec.nx, spec.ny, spec.nz);
    forest.refine_tree(forest.tree_at(0, 0, 1), 2);
    forest.balance();
    return forest.mesh(spec);
  };
  SECTION("uniform") {
    const StructuredMeshSpec spec{3, 2, 2, -1.0, 2.0, 0.0, 0.5, 0.25, 1.0};
    const ForestMesh fm = build(spec);
    check_hanging_mesh(spec, fm);
    CHECK(*std::max_element(fm.cell_level.begin(), fm.cell_level.end()) == 2);
    // The trees at i = 2 do not touch the refined one and stay at level 0.
    CHECK(std::count(fm.cell_level.begin(), fm.cell_level.end(), 0) == 4);
  }
  SECTION("graded in x") {
    StructuredMeshSpec spec{3, 2, 2, 0.0, 1.0, 0.0, 0.3, 0.0, 0.2};
    spec.x_nodes = {0.0, 0.1, 0.4, 1.0};
    check_hanging_mesh(spec, build(spec));
  }
  SECTION("polar, a quarter annulus") {
    StructuredMeshSpec spec{3, 6, 2, 0.5, 1.0, 0.0, 90.0, 0.0, 0.1};
    spec.mapping = MeshMapping::Polar;
    const ForestMesh fm = build(spec);
    check_hanging_mesh(spec, fm);
    // A node inside a tree on the arc r = 1 is on it.
    for (Index p = 0; p < fm.mesh.num_nodes(); ++p) {
      const double r = std::hypot(fm.mesh.node_x[p], fm.mesh.node_y[p]);
      CHECK((std::abs(r - 1.0) < 1e-15 || r < 1.0 - 1e-6));
    }
  }
}

TEST_CASE("Forest::mesh: refined everywhere, the finer structured mesh", "[forest]") {
  // Every tree of a 2 x 1 x 1 brick refined once: the 4 x 2 x 2 structured
  // mesh, its counts, no hanging node, its nodes to round-off.
  const StructuredMeshSpec coarse{2, 1, 1, 0.0, 1.0, 0.0, 0.5, 0.0, 0.3};
  Forest forest(2, 1, 1);
  forest.refine(coarse, [](const Vec3&) { return 1; });
  const ForestMesh fm = forest.mesh(coarse);
  const Mesh s = generate_structured_mesh({4, 2, 2, 0.0, 1.0, 0.0, 0.5, 0.0, 0.3});
  check_hanging_mesh(coarse, fm);
  CHECK(fm.mesh.num_cells() == s.num_cells());
  CHECK(fm.mesh.num_nodes() == s.num_nodes());
  CHECK(fm.mesh.num_faces() == s.num_faces());
  CHECK(std::count(fm.node_hanging.begin(), fm.node_hanging.end(), true) == 0);
  // Nodes at the same points (x_min + i dx / 2 against x_min + i (dx / 2)).
  for (Index p = 0; p < s.num_nodes(); ++p) {
    double nearest = 1.0;
    for (Index q = 0; q < fm.mesh.num_nodes(); ++q) {
      nearest = std::min(nearest, std::hypot(fm.mesh.node_x[q] - s.node_x[p],
                                             fm.mesh.node_y[q] - s.node_y[p],
                                             fm.mesh.node_z[q] - s.node_z[p]));
    }
    CHECK(nearest < 1e-15);
  }
}

TEST_CASE("Forest::refine: by position, up to the level asked", "[forest]") {
  // 4 x 1 x 1 trees on [0, 4]: the leaves whose centers have x < 1.5 go to
  // level 2, tree 0's 64; tree 1 (center 1.5) and the rest stay, and
  // balance brings tree 1 to level 1 next to them: 64 + 8 + 2 cells.
  const StructuredMeshSpec spec{4, 1, 1, 0.0, 4.0, 0.0, 1.0, 0.0, 1.0};
  Forest forest(4, 1, 1);
  forest.refine(spec, [](const Vec3& x) { return x[0] < 1.5 ? 2 : 0; });
  CHECK(forest.leaves_per_level() == std::vector<std::int64_t>{3, 0, 64});
  forest.balance();
  CHECK(forest.leaves_per_level() == std::vector<std::int64_t>{2, 8, 64});
  check_hanging_mesh(spec, forest.mesh(spec));
}

// Forest::adapt (Task 37): refine and coarsen by flag, then balance, and the
// ancestry of each new leaf. A 3 x 2 x 1 brick, tree (0, 0, 0) at level 1.
TEST_CASE("Forest::adapt: refine, coarsen, balance and each leaf's ancestry", "[forest]") {
  using hydro::forest::Ancestry;
  using hydro::forest::Fate;
  using hydro::forest::octant_length;
  const StructuredMeshSpec box{3, 2, 1, 0.0, 3.0, 0.0, 2.0, 0.0, 1.0};
  Forest forest(3, 2, 1);
  forest.refine_tree(forest.tree_at(0, 0, 0), 1);
  const ForestMesh before = forest.mesh(box);
  REQUIRE(before.mesh.num_cells() == 13);

  // A copy is independent: adapting it leaves the original alone.
  Forest copy = forest;
  std::vector<int> flag(13, 0);
  for (Index c = 0; c < 13; ++c) flag[c] = before.cell_level[c] == 1 ? -1 : 0;
  std::vector<Ancestry> a = copy.adapt(flag);
  CHECK(copy.num_leaves() == 6);
  CHECK(forest.num_leaves() == 13);
  REQUIRE(a.size() == 6);
  int coarsened = 0;
  for (std::size_t d = 0; d < a.size(); ++d) {
    if (a[d].fate != Fate::Coarsened) {
      CHECK(a[d].fate == Fate::Kept);
      CHECK(before.cell_level[a[d].old[0]] == 0);
      continue;
    }
    ++coarsened;
    // Child k is the old leaf at the coarse cell's corner k.
    const ForestMesh after = copy.mesh(box);
    for (int k = 0; k < 8; ++k) {
      const auto& o = before.cell_origin[a[d].old[k]];
      const std::int64_t h = octant_length(1);
      CHECK(o == hydro::forest::LatticePoint{after.cell_origin[d][0] + (k & 1) * h,
                                             after.cell_origin[d][1] + ((k >> 1) & 1) * h,
                                             after.cell_origin[d][2] + (k >> 2) * h});
    }
  }
  CHECK(coarsened == 1);

  // An incomplete family is not coarsened; refining one level-1 leaf to
  // level 2 makes the balance refine tree (1, 0, 0)'s leaf at its side.
  flag.assign(13, 0);
  Index first_fine = -1;
  for (Index c = 0; c < 13; ++c) {
    if (before.cell_level[c] != 1) continue;
    if (first_fine < 0) {
      first_fine = c;
      flag[c] = -1;
    }
  }
  // The level-1 leaf at the +x, +y, +z corner of tree (0, 0, 0) (child 7).
  Index corner7 = -1;
  for (Index c = 0; c < 13; ++c) {
    const auto& o = before.cell_origin[c];
    if (before.cell_level[c] == 1 && o[0] > 0 && o[1] > 0 && o[2] > 0) corner7 = c;
  }
  REQUIRE(corner7 >= 0);
  flag[corner7] = 1;
  a = forest.adapt(flag);
  CHECK(forest.is_balanced());
  int refined = 0, kept = 0;
  std::vector<int> refined_parents;
  for (const Ancestry& x : a) {
    if (x.fate == Fate::Refined) {
      ++refined;
      if (std::find(refined_parents.begin(), refined_parents.end(), x.old[0]) == refined_parents.end()) {
        refined_parents.push_back(x.old[0]);
      }
    }
    kept += x.fate == Fate::Kept;
    CHECK(x.fate != Fate::Coarsened);
  }
  // corner7 by its flag; the level-0 trees it touches through a face, an
  // edge or a corner by balance: (1, 0, 0), (0, 1, 0) and (1, 1, 0).
  CHECK(refined_parents.size() == 4);
  CHECK(std::find(refined_parents.begin(), refined_parents.end(), corner7) != refined_parents.end());
  CHECK(refined == 32);
  CHECK(kept == 13 - 4);

  CHECK_THROWS_AS(forest.adapt(std::vector<int>(3, 0)), std::invalid_argument);
  CHECK_THROWS_AS(forest.adapt(std::vector<int>(a.size(), 2)), std::invalid_argument);
}
