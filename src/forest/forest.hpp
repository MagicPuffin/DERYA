#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "mesh.hpp"

// p4est's types, declared so this header needs no p4est header.
struct p8est;
struct p8est_connectivity;

namespace hydro::forest {

// The faces of a forest's leaves, as p8est_iterate visits them. A hanging
// face is one coarse leaf face against four finer ones, counted once.
struct FaceCounts {
  std::int64_t boundary = 0;    // on the domain boundary
  std::int64_t conforming = 0;  // two leaves of the same level
  std::int64_t hanging = 0;     // one leaf against four of the next level
};

// A forest's leaves as a mesh::Mesh (decisions.md, "The forest behind
// Mesh"), with what the mesh alone does not say about each cell.
struct ForestMesh {
  mesh::Mesh mesh;
  std::vector<std::int64_t> cell_tree;  // the tree of each cell's octant
  std::vector<int> cell_level;          // its octant's level
};

// A p8est forest on a brick of nx x ny x nz trees, one tree per base cell
// (decisions.md, "Mesh layout"), on one rank. Not periodic.
// Not copyable; it owns the connectivity and the forest.
class Forest {
 public:
  Forest(int nx, int ny, int nz);
  ~Forest();
  Forest(const Forest&) = delete;
  Forest& operator=(const Forest&) = delete;

  std::int64_t num_trees() const;
  std::int64_t num_leaves() const;

  // Leaves per level, index = level, up to the forest's finest level.
  std::vector<std::int64_t> leaves_per_level() const;

  // The tree at brick position (i, j, k). p4est numbers a brick's trees
  // along a space-filling curve, not lexicographically.
  std::int64_t tree_at(int i, int j, int k) const;

  // Refines every leaf of a tree, recursively, up to level.
  void refine_tree(std::int64_t tree, int level);

  // 2:1 balance across faces, edges and corners.
  void balance();
  bool is_balanced() const;

  FaceCounts count_faces() const;

  // The leaves as a mesh (paper Sec. 4.2.3, with no hanging nodes yet), on
  // the box of spec, whose nx x ny x nz must be the brick's:
  //   - cells: the leaves in p4est's order (trees along the brick's
  //     space-filling curve, octants in Morton order within a tree), each a
  //     hex whose 8 corners are its octant's corners in p4est's order (corner
  //     c at offset (c & 1, (c >> 1) & 1, c >> 2)), and its 6 faces in
  //     p4est's order, -x, +x, -y, +y, -z, +z (mesh.hpp's conventions);
  //   - nodes: numbered in the order a loop over the cells, then their
  //     corners, first reaches them (the paper's first pass), the corner at
  //     brick lattice point (i, j, k) placed at
  //     mesh::structured_node_position(spec, i, j, k), so exactly where the
  //     structured generator puts its node (i, j, k);
  //   - faces: numbered in the order a loop over the cells, then their faces,
  //     first reaches them, each owned by the first cell that reaches it (the
  //     lower-numbered), a boundary face tagged with its side.
  // Throws std::invalid_argument if spec is invalid (mesh::check_structured_
  // spec) or not the brick's, or is polar down to r = 0 (an axis, whose
  // nodes only the structured generator merges), and if a leaf is refined.
  ForestMesh mesh(const mesh::StructuredMeshSpec& spec) const;

 private:
  int nx_, ny_, nz_;
  std::vector<std::int64_t> tree_at_;  // by i + nx (j + ny k)
  p8est_connectivity* conn_ = nullptr;
  p8est* p8est_ = nullptr;
};

}  // namespace hydro::forest
