#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include "forest.hpp"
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
  // Refined leaves (hanging nodes) are not meshed yet.
  forest.refine_tree(0, 1);
  CHECK_THROWS_AS(forest.mesh(spec), std::invalid_argument);
}
