#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "mesh.hpp"

// p4est's types, declared so this header needs no p4est header.
struct p8est;
struct p8est_connectivity;

namespace hydro::forest {

// A point of the brick's lattice: P8EST_ROOT_LEN (kRootLength) units per
// tree, the tree at brick position (i, j, k) spanning [i kRootLength, (i + 1)
// kRootLength] in x and so on. The brick's trees share one orientation, so
// this is one coordinate system for the whole forest.
using LatticePoint = std::array<std::int64_t, 3>;
inline constexpr std::int64_t kRootLength = std::int64_t{1} << 30;  // P8EST_ROOT_LEN

// The lattice length of an octant's edge at level l.
inline constexpr std::int64_t octant_length(int level) { return kRootLength >> level; }

// The faces of a forest's leaves, as p8est_iterate visits them. A hanging
// face is one coarse leaf face against four finer ones, counted once.
struct FaceCounts {
  std::int64_t boundary = 0;    // on the domain boundary
  std::int64_t conforming = 0;  // two leaves of the same level
  std::int64_t hanging = 0;     // one leaf against four of the next level
};

// A forest's leaves as a mesh::Mesh (decisions.md, "The forest behind
// Mesh"), with what the mesh alone does not say about its cells and nodes,
// per local cell and node (on several ranks, the rank's cells and ghosts;
// their global indices in mesh.partition).
struct ForestMesh {
  mesh::Mesh mesh;
  std::vector<std::int64_t> cell_tree;  // the tree of each cell's octant
  std::vector<int> cell_level;          // its octant's level
  // Whether each node hangs: it is on an edge or a face of some cell's
  // octant without being one of its corners (paper Sec. 4.2). Of a local
  // cell: at an external node (mesh::Partition) a cell that is not local
  // may make it hang too.
  std::vector<bool> node_hanging;
  // Each cell's octant corner 0 (its lowest), and each node, as lattice
  // points.
  std::vector<LatticePoint> cell_origin;
  std::vector<LatticePoint> node_lattice;
};

// What one Forest::adapt made of each new leaf, from the leaves before it
// (indices in the old leaf order, Forest::mesh's cell order).
enum class Fate { Kept, Refined, Coarsened };
struct Ancestry {
  Fate fate = Fate::Kept;
  // Kept: old[0] is the same leaf. Refined: old[0] is its parent and child
  // its child id (p4est's, the parent's corner it shares). Coarsened: old
  // are its 8 children, by child id (child k shares its corner k).
  std::array<mesh::Index, 8> old{};
  int child = -1;
};

// A p8est forest on a brick of nx x ny x nz trees, one tree per base cell
// (decisions.md, "Mesh layout"). Not periodic. Its leaves are split between
// the MPI ranks (sync::Session) in contiguous runs of p4est's order (paper
// Sec. 4.1.2): each rank holds its own, and the calls below that change or
// read the whole forest are collective (every rank calls them, in the same
// order). A copy is a deep copy of this rank's leaves sharing the
// (immutable) connectivity, so a regrid can adapt a copy and drop it.
class Forest {
 public:
  // The ranks a forest is split between: all of them (MPI_COMM_WORLD), or
  // this rank alone (MPI_COMM_SELF: the whole forest here, as on one rank;
  // for tests comparing a rank's mesh with the whole one).
  enum class Ranks { All, ThisRank };
  Forest(int nx, int ny, int nz, Ranks ranks = Ranks::All);
  ~Forest();
  Forest(const Forest& other);
  Forest& operator=(Forest other);
  Forest(Forest&& other) noexcept;

  std::int64_t num_trees() const;
  // Leaves over all ranks, and this rank's.
  std::int64_t num_leaves() const;
  std::int64_t num_local_leaves() const;

  // Leaves per level over all ranks, index = level, up to the forest's
  // finest level. Collective.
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

  // 2:1 balance across faces, edges and corners. Collective.
  void balance();

  // Repartitions the leaves evenly over the ranks (p8est_partition), each
  // family of 8 siblings on one rank so that it can be coarsened (paper Sec.
  // 4.1.2). Collective. On one rank nothing moves.
  void partition();
  // The same, carrying data along: data holds one byte string per leaf of
  // this rank before (leaf order; none on a rank with no leaf), the result
  // one per leaf after. Throws std::invalid_argument if data is not one per
  // leaf.
  std::vector<std::vector<unsigned char>> partition(
      const std::vector<std::vector<unsigned char>>& data);

  // One regrid's topology (paper Sec. 5.4): flag holds one entry per leaf of
  // this rank, in leaf order (Forest::mesh's own cells): +1 refines the leaf once, -1 asks
  // to coarsen it, 0 keeps it. A family of 8 sibling leaves is coarsened
  // into its parent only if all 8 ask to. Then 2:1 balance, which may refine
  // more leaves (once each at most, the forest having been balanced) or
  // split a coarsened parent again (its children then count as kept).
  // Returns the ancestry of each new leaf of this rank, in the new leaf
  // order (a family is coarsened only on one rank, which partition keeps
  // it on; leaves do not change rank here). Collective. Throws
  // std::invalid_argument if flag is not one entry per leaf of -1, 0 or +1,
  // if a leaf at P8EST_QMAXLEVEL is flagged to refine, or if the forest is
  // not balanced.
  std::vector<Ancestry> adapt(const std::vector<int>& flag);
  bool is_balanced() const;

  // This rank's leaves' faces (on one rank, all of them).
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
  // On several ranks, each rank's mesh (mesh::Partition): its own leaves and
  // p4est's full ghost layer (every other rank's leaf touching one of them,
  // the paper's Sec. 4.2.2), all in global order, the ghosts' shapes (which
  // edge midpoints and face centers are nodes, and whether the leaf across
  // each side is coarser) from their owners (p8est_ghost_exchange_custom),
  // so each ghost has the nodes and faces it has on its owner. A ghost's
  // face whose other cell is not local (external) belongs to the lower of
  // the two in global order, its nodes in that cell's order; a node that is
  // no local leaf's corner (a ghost's far hanging node) is numbered after
  // the corners. The other ForestMesh fields are per local cell and node.
  // On one rank the mesh above, with no partition. Collective.
  // Throws std::invalid_argument if spec is invalid (mesh::check_structured_
  // spec) or not the brick's, or is polar down to r = 0 (an axis, whose
  // nodes only the structured generator merges), and if the forest is not
  // 2:1 balanced.
  ForestMesh mesh(const mesh::StructuredMeshSpec& spec) const;

 private:
  int nx_, ny_, nz_;
  std::vector<std::int64_t> tree_at_;          // by i + nx (j + ny k)
  std::vector<std::array<int, 3>> tree_brick_;  // each tree's (i, j, k)
  std::shared_ptr<p8est_connectivity> conn_;
  p8est* p8est_ = nullptr;
};

}  // namespace hydro::forest
