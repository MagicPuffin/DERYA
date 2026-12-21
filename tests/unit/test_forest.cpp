#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <set>
#include <vector>

#include "forest.hpp"

using hydro::forest::FaceCounts;
using hydro::forest::Forest;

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
