#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "mesh.hpp"

// p4est's types, declared so this header needs no p4est header.
struct p8est;

namespace hydro::forest {

// A point of the forest's lattice. Each block (Block) is a brick of trees on
// its own lattice, P8EST_ROOT_LEN (kRootLength) units per tree, the tree at
// brick position (i, j, k) spanning [i kRootLength, (i + 1) kRootLength] in x
// and so on: a block's trees share one orientation, so this is one
// coordinate system for the block. The blocks' lattices lie side by side
// along x, block b's from x = Forest::block_origin(b), one tree after the
// end of the previous one's, so every point of a block is one lattice point
// (block 0's, a brick's, from 0). A point on a side, edge or corner that
// blocks share has a lattice point in each; Forest::canonical names it by
// the lowest (its lowest block's).
using LatticePoint = std::array<std::int64_t, 3>;
inline constexpr std::int64_t kRootLength = std::int64_t{1} << 30;  // P8EST_ROOT_LEN
// The finest level a leaf can have (P8EST_QMAXLEVEL).
inline constexpr int kMaxLevel = 29;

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
  // Each cell's octant corner 0 (its lowest in its block's lattice), and
  // each node, as lattice points: a node by its canonical one
  // (Forest::canonical), the same on every rank.
  std::vector<LatticePoint> cell_origin;
  std::vector<LatticePoint> node_lattice;
};

// A block of a multi-block forest (decisions.md, "v0.5 setups"): a brick of
// trees[0] x trees[1] x trees[2] trees. Blocks are glued by their corners'
// names: corners[k] names its corner k, in p4est's order (at (k & 1, (k >>
// 1) & 1, k >> 2) of the block's box), and two blocks whose sides have the
// same 4 names are glued along those sides, conformally, in the orientation
// the names give (their trees must match there), two with an edge's 2 names
// along that edge, two with a name at that corner. A block's 8 names are
// distinct (no block is glued to itself). position maps a point of the
// block's lattice, in trees (u in [0, trees[a]] along axis a), to space;
// none places it at u itself (blocks then overlap: a mesh for its topology).
// Along a side shared by blocks the forest places a node by its lowest
// block's position (Forest::canonical), so the blocks' positions need agree
// there only to round-off. side_tag is the boundary (mesh::Mesh::
// face_boundary, the bc::BoundarySet index) of each side of the block (-x,
// +x, -y, +y, -z, +z of its lattice) that no other block shares.
struct Block {
  std::array<int, 3> trees = {1, 1, 1};
  std::array<std::int64_t, 8> corners = {0, 1, 2, 3, 4, 5, 6, 7};
  std::function<mesh::Vec3(const mesh::Vec3&)> position;
  std::array<int, 6> side_tag = {0, 1, 2, 3, 4, 5};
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

// A p8est forest on blocks, each a brick of trees, one tree per base cell
// (decisions.md, "Mesh layout", "v0.5 setups"): one block, a brick of nx x
// ny x nz trees, or several glued in any orientation (Block). Not periodic.
// p4est's connectivity is made from the blocks' tree vertices, a vertex
// shared where the blocks' corner names glue them, and connected by
// p8est_connectivity_complete; each block's trees are numbered in a row,
// block by block, along the space-filling curve p4est's brick of the
// block's counts has (p8est_connectivity_new_brick), so a one-block forest
// has a brick's trees. Its leaves are split between the MPI ranks
// (sync::Session) in contiguous runs of p4est's order (paper Sec. 4.1.2):
// each rank holds its own, and the calls below that change or read the
// whole forest are collective (every rank calls them, in the same order). A
// copy is a deep copy of this rank's leaves sharing the (immutable) blocks
// and connectivity, so a regrid can adapt a copy and drop it.
class Forest {
 public:
  // The ranks a forest is split between: all of them (MPI_COMM_WORLD), or
  // this rank alone (MPI_COMM_SELF: the whole forest here, as on one rank;
  // for tests comparing a rank's mesh with the whole one).
  enum class Ranks { All, ThisRank };
  // A brick of nx x ny x nz trees: one block, its names 0 to 7, no position.
  Forest(int nx, int ny, int nz, Ranks ranks = Ranks::All);
  // Throws std::invalid_argument if there is no block, if a block has fewer
  // than 1 tree along an axis, two corners of one name, or a side tag
  // outside [0, mesh::kNumSides), if two blocks share a side's names the same
  // way round (mirror images, which no rotation glues) or three blocks do,
  // if two blocks glued along a side or an edge have different trees there,
  // or if p4est's connectivity of the blocks does not join the tree corners
  // their names do.
  explicit Forest(std::vector<Block> blocks, Ranks ranks = Ranks::All);
  ~Forest();
  Forest(const Forest& other);
  Forest& operator=(Forest other);
  Forest(Forest&& other) noexcept;

  int num_blocks() const;
  std::int64_t num_trees() const;
  // Leaves over all ranks, and this rank's.
  std::int64_t num_leaves() const;
  std::int64_t num_local_leaves() const;

  // Leaves per level over all ranks, index = level, up to the forest's
  // finest level. Collective.
  std::vector<std::int64_t> leaves_per_level() const;

  // The tree at brick position (i, j, k) of a block (of block 0 without
  // one). p4est numbers a brick's trees along a space-filling curve, not
  // lexicographically.
  std::int64_t tree_at(int i, int j, int k) const;
  std::int64_t tree_at(int block, int i, int j, int k) const;

  // The lattice x of a block's first corner (LatticePoint).
  std::int64_t block_origin(int block) const;

  // The lattice point by which the forest names the point p of a block's
  // lattice (LatticePoint): p itself off the sides, edges and corners its
  // block shares, else the lowest of the point's lattice points, found
  // through p4est's face, edge and corner transforms between the trees that
  // hold it. Throws std::invalid_argument if p is in no block.
  LatticePoint canonical(const LatticePoint& p) const;

  // Refines every leaf of a tree, recursively, up to level.
  void refine_tree(std::int64_t tree, int level);
  // The same for every tree at once, tree t up to level[t]. Throws
  // std::invalid_argument if level is not one per tree, std::out_of_range if
  // a level is outside [0, P8EST_QMAXLEVEL].
  void refine_trees(const std::vector<int>& level);

  // Refines, recursively, every leaf below level_at(x) at its center x: the
  // mapping of its octant's center to the box of spec (mesh::
  // structured_position, where mesh(spec) puts a node there) on a one-block
  // forest, whose trees must be spec's nx x ny x nz; or by its block's
  // position (where mesh() puts a node there). level_at is called from
  // p4est's callbacks, so it must not throw; levels above P8EST_QMAXLEVEL
  // count as that. Throws std::invalid_argument if spec is invalid or not
  // the block's.
  void refine(const mesh::StructuredMeshSpec& spec,
              const std::function<int(const mesh::Vec3&)>& level_at);
  void refine(const std::function<int(const mesh::Vec3&)>& level_at);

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

  // The leaves as a mesh (paper Sec. 4.2.3), on the box of spec, a one-block
  // forest whose trees must be spec's nx x ny x nz; or, mesh(), placed by
  // the blocks' positions. A leaf at lattice point (i, j, k) of its block,
  // not necessarily integers (a leaf of level l is 2^-l of a tree), and a
  // block's trees all share one orientation, so leaves and nodes are found
  // by their lattice points (LatticePoint), a point on a side, edge or
  // corner that blocks share by its canonical one:
  //   - cells: the leaves in p4est's order (blocks in order, each one's
  //     trees along its space-filling curve, octants in Morton order within
  //     a tree). A cell's nodes are its octant's 8 corners in p4est's order
  //     (corner c at offset (c & 1, (c >> 1) & 1, c >> 2) in its block's
  //     lattice), then its hanging nodes: the midpoints of its 12 edges
  //     (p4est's edge order) and the centers of its 6 faces (-x, +x, -y, +y,
  //     -z, +z) where a finer leaf has a corner, the paper's augmented cell
  //     (Fig. 6) without its unused nodes. 2:1 balance leaves no other points
  //     of a leaf's boundary to be corners of another;
  //   - cell faces: side by side, -x, +x, -y, +y, -z, +z of the cell's block
  //     (mesh.hpp's conventions). A side with a face-hanging node is against
  //     four finer leaves and is four quads, one per corner of the side, in
  //     the side's corner order (corner, edge midpoint, face center, edge
  //     midpoint); otherwise one polygon, its corners with the edge-hanging
  //     nodes between them, 4 to 8 nodes;
  //   - nodes: numbered in the order a loop over the cells, then their
  //     corners, first reaches them (the paper's first pass; every node is a
  //     corner of some leaf), placed at mesh::structured_position of their
  //     lattice point: a tree's corner exactly where the structured
  //     generator puts its node, a node inside a tree by the box's mapping
  //     (decisions.md, "The forest behind Mesh"); by mesh(), at its canonical
  //     lattice point's block's position;
  //   - faces: numbered in the order a loop over the cells, then their cell
  //     faces, first reaches them (a face found from its two cells by its
  //     center's canonical lattice point), each owned by the first cell that
  //     reaches it (the lower-numbered), a boundary face (one on a tree face
  //     with no tree across, p4est's connectivity) tagged with its block
  //     side's tag (Block::side_tag; a brick's sides their own).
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
  // A ghost's face across a block side is found with the leaf across in its
  // own tree's coordinates (p8est_quadrant_face_neighbor_extra), so its
  // nodes take that leaf's order in its own block.
  // On one rank the mesh above, with no partition. Collective.
  // Throws std::invalid_argument if spec is invalid (mesh::check_structured_
  // spec) or not the block's, or is polar down to r = 0 (an axis, whose
  // nodes only the structured generator merges), and if the forest is not
  // 2:1 balanced.
  ForestMesh mesh(const mesh::StructuredMeshSpec& spec) const;
  ForestMesh mesh() const;

  // The blocks and p4est's connectivity, shared by copies (forest.cpp).
  struct Layout;

 private:
  // Where mesh and refine place a lattice point: on spec's box, or (null)
  // by the blocks' positions.
  ForestMesh build_mesh(const mesh::StructuredMeshSpec* spec) const;
  void refine_at(const mesh::StructuredMeshSpec* spec,
                 const std::function<int(const mesh::Vec3&)>& level_at);

  std::shared_ptr<const Layout> layout_;
  p8est* p8est_ = nullptr;
};

}  // namespace hydro::forest
