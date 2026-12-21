#pragma once

#include <array>
#include <cstdint>
#include <functional>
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
// Mesh"), with what the mesh alone does not say about its cells and nodes.
struct ForestMesh {
  mesh::Mesh mesh;
  std::vector<std::int64_t> cell_tree;  // the tree of each cell's octant
  std::vector<int> cell_level;          // its octant's level
  // Whether each node hangs: it is on an edge or a face of some cell's
  // octant without being one of its corners (paper Sec. 4.2).
  std::vector<bool> node_hanging;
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

  // Refines, recursively, every leaf below level_at(x) at its center x: the
  // mapping of its octant's center to the box of spec (mesh::
  // structured_position, where mesh() puts a node there), whose nx x ny x nz
  // must be the brick's. level_at is called from p4est's callbacks, so it
  // must not throw; levels above P8EST_QMAXLEVEL count as that. Throws
  // std::invalid_argument if spec is invalid or not the brick's.
  void refine(const mesh::StructuredMeshSpec& spec,
              const std::function<int(const mesh::Vec3&)>& level_at);

  // 2:1 balance across faces, edges and corners.
  void balance();
  bool is_balanced() const;

  FaceCounts count_faces() const;

  // The leaves as a mesh (paper Sec. 4.2.3), on the box of spec, whose
  // nx x ny x nz must be the brick's. A leaf at lattice point (i, j, k) of
  // the box, not necessarily integers (a leaf of level l is 2^-l of a tree),
  // and the brick's trees all share one orientation, so leaves and nodes are
  // found by their lattice points:
  //   - cells: the leaves in p4est's order (trees along the brick's
  //     space-filling curve, octants in Morton order within a tree). A cell's
  //     nodes are its octant's 8 corners in p4est's order (corner c at
  //     offset (c & 1, (c >> 1) & 1, c >> 2)), then its hanging nodes: the
  //     midpoints of its 12 edges (p4est's edge order) and the centers of its
  //     6 faces (-x, +x, -y, +y, -z, +z) where a finer leaf has a corner, the
  //     paper's augmented cell (Fig. 6) without its unused nodes. 2:1 balance
  //     leaves no other points of a leaf's boundary to be corners of another;
  //   - cell faces: side by side, -x, +x, -y, +y, -z, +z (mesh.hpp's
  //     conventions). A side with a face-hanging node is against four finer
  //     leaves and is four quads, one per corner of the side, in the side's
  //     corner order (corner, edge midpoint, face center, edge midpoint);
  //     otherwise one polygon, its corners with the edge-hanging nodes
  //     between them, 4 to 8 nodes;
  //   - nodes: numbered in the order a loop over the cells, then their
  //     corners, first reaches them (the paper's first pass; every node is a
  //     corner of some leaf), placed at mesh::structured_position of their
  //     lattice point: a tree's corner exactly where the structured
  //     generator puts its node, a node inside a tree by the box's mapping
  //     (decisions.md, "The forest behind Mesh");
  //   - faces: numbered in the order a loop over the cells, then their cell
  //     faces, first reaches them, each owned by the first cell that reaches
  //     it (the lower-numbered), a boundary face tagged with its side.
  // Throws std::invalid_argument if spec is invalid (mesh::check_structured_
  // spec) or not the brick's, or is polar down to r = 0 (an axis, whose
  // nodes only the structured generator merges), and if the forest is not
  // 2:1 balanced.
  ForestMesh mesh(const mesh::StructuredMeshSpec& spec) const;

 private:
  int nx_, ny_, nz_;
  std::vector<std::int64_t> tree_at_;          // by i + nx (j + ny k)
  std::vector<std::array<int, 3>> tree_brick_;  // each tree's (i, j, k)
  p8est_connectivity* conn_ = nullptr;
  p8est* p8est_ = nullptr;
};

}  // namespace hydro::forest
