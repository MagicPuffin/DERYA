#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "sync.hpp"

namespace hydro::mesh {

// Local entity index: of this rank's entities, ghosts included (Partition).
using Index = std::int32_t;

// Face neighbor of a boundary face.
inline constexpr Index kNoCell = -1;

// face_boundary of an interior face.
inline constexpr int kInteriorFace = -1;

// Point or vector in 3D.
using Vec3 = std::array<double, 3>;

// Number of domain sides (-x, +x, -y, +y, -z, +z), the values of
// face_boundary on boundary faces.
inline constexpr int kNumSides = 6;

// Largest number of nodes of a cell the solver's per-cell buffers hold: an
// octant whose 12 edges and 6 faces all carry hanging nodes has 8 + 12 + 6.
// node_corners checks it.
inline constexpr int kMaxCellNodes = 26;

// The entries [first, last) of a flat (CSR) array, as a range.
struct IndexRange {
  const Index* first;
  const Index* last;
  const Index* begin() const { return first; }
  const Index* end() const { return last; }
  Index size() const { return static_cast<Index>(last - first); }
  Index operator[](Index i) const { return first[i]; }
};

// The integers [first, last), as a range: the flat indices of one cell's
// entries in a CSR array.
struct Interval {
  Index first;
  Index last;
  struct iterator {
    Index i;
    Index operator*() const { return i; }
    iterator& operator++() {
      ++i;
      return *this;
    }
    bool operator!=(const iterator& o) const { return i != o.i; }
  };
  iterator begin() const { return {first}; }
  iterator end() const { return {last}; }
  Index size() const { return last - first; }
};

// How a mesh is split between MPI ranks (Colaïtis, Guisset & Breil, SSRN
// 5167115, Sec. 4.2.2; decisions.md, "Parallelism"). A rank's mesh holds its
// own cells and, as ghosts, every other rank's cell that shares a node with
// one of them (p4est's full ghost layer), all in global cell order (p4est's
// leaf order, the cells' order on one rank), so a node's gather over its
// cells runs in global order. Each ghost cell is complete: its nodes and
// faces are those it has on its owner, its faces' node order the global one.
// Its nodes that are not internal are external: a ghost's far side.
struct Partition {
  // This rank's cells are [owned_first, owned_last); the others are ghosts.
  std::int32_t owned_first = 0;
  std::int32_t owned_last = 0;
  // Each local cell's global index (its index on one rank), and their count.
  std::vector<std::int64_t> cell_global;
  std::int64_t global_cells = 0;
  // Per node: internal, a node of an owned cell (all of its cells are then
  // local, so a gather there is complete); owned, internal and this rank's
  // by the paper's rule, the rank of the lowest cell that has it as an
  // octant corner, which numbers it on one rank. The owned nodes in local
  // order are in global order.
  std::vector<char> node_internal;
  std::vector<char> node_owned;
  std::int64_t global_nodes = 0;
  // Exchange plans: each ghost cell from its owner; each external node from
  // the owner of the first ghost cell it is a node of (internal there).
  sync::Halo cells;
  sync::Halo nodes;
};

// 3D unstructured polyhedral mesh: node coordinates (SoA) plus connectivity,
// stored flat with offsets (CSR). "2D" problems run as a one-cell-thick slab
// (nz = 1), see decisions.md.
//
// Entities and their flat indices:
//   - corner g: one node of one cell. Cell c's corners are
//     g in [cell_node_offset[c], cell_node_offset[c + 1]), its local corner k
//     being g - cell_node_offset[c]; cell_nodes[g] is the node. The first 8
//     are the cell's octant corners (on the hand-rolled mesh, every cell is a
//     hex with only those 8).
//   - cell face j: one face as seen from one cell. Cell c's are j in
//     [cell_face_offset[c], cell_face_offset[c + 1]), local face l being
//     j - cell_face_offset[c]; cell_faces[j] is the mesh face.
//   - face corner e: one node of one cell face. Cell face j's are e in
//     [cell_face_corner_offset[j], cell_face_corner_offset[j + 1]), ordered
//     by the right-hand rule with the normal out of the cell;
//     cell_face_corners[e] is the corner g it is at. A cell's face corners
//     are contiguous, local face by local face (face_corners).
//   - face node: face f's nodes are face_nodes[face_node_offset[f] ..
//     face_node_offset[f + 1]).
//   - cell_face_side[j]: the side of its cell's octant, -x, +x, -y, +y, -z,
//     +z (0..5), that cell face j lies on. A cell's faces come side by side,
//     in that order; an octant face against four finer cells is four cell
//     faces with one side (on the hand-rolled mesh, cell face l is side l).
//
// Conventions:
//   - Every face has an owner cell; its face_nodes are ordered so the
//     right-hand normal points out of the owner, into the neighbor. Boundary
//     faces have neighbor kNoCell.
//   - face_boundary is the domain side of a boundary face, numbered -x, +x,
//     -y, +y, -z, +z (kNumSides of them), and kInteriorFace for an interior
//     face.
//   - The node lists of a cell or a face may repeat a node (a polar mesh's
//     axis prisms, below).
//   - With a partition, a face of a ghost cell whose other cell is not local
//     is external: an interior face (kInteriorFace) with one local cell, the
//     other side kNoCell. The local cell is its owner or its neighbor as in
//     the global mesh, so its node order is the global one.
struct Mesh {
  std::vector<double> node_x;
  std::vector<double> node_y;
  std::vector<double> node_z;

  std::vector<Index> cell_node_offset = {0};
  std::vector<Index> cell_nodes;
  std::vector<Index> cell_face_offset = {0};
  std::vector<Index> cell_faces;
  std::vector<Index> cell_face_corner_offset = {0};
  std::vector<Index> cell_face_corners;
  std::vector<int> cell_face_side;
  // Each cell's octant level on a forest mesh (forest::Forest::mesh, ghosts
  // included); empty on the hand-rolled mesh, whose cells are of one level.
  std::vector<int> cell_level;

  std::vector<Index> face_node_offset = {0};
  std::vector<Index> face_nodes;
  std::vector<Index> face_owner;
  std::vector<Index> face_neighbor;
  std::vector<int> face_boundary;

  // The split between ranks; null on one rank (every cell owned, every node
  // internal and owned).
  std::shared_ptr<const Partition> partition;

  Index num_nodes() const { return static_cast<Index>(node_x.size()); }
  Index num_cells() const { return static_cast<Index>(cell_node_offset.size()) - 1; }
  Index num_faces() const { return static_cast<Index>(face_owner.size()); }
  // Total corners and face corners, the sizes of per-corner and
  // per-face-corner arrays.
  Index num_corners() const { return static_cast<Index>(cell_nodes.size()); }
  Index num_face_corners() const { return static_cast<Index>(cell_face_corners.size()); }

  // Cell c's nodes, in local corner order.
  IndexRange cell_nodes_of(Index c) const {
    return {cell_nodes.data() + cell_node_offset[c], cell_nodes.data() + cell_node_offset[c + 1]};
  }
  // Cell c's faces, in local face order.
  IndexRange cell_faces_of(Index c) const {
    return {cell_faces.data() + cell_face_offset[c], cell_faces.data() + cell_face_offset[c + 1]};
  }
  // Face f's nodes, in the owner's orientation.
  IndexRange face_nodes_of(Index f) const {
    return {face_nodes.data() + face_node_offset[f], face_nodes.data() + face_node_offset[f + 1]};
  }
  // Cell c's corners g.
  Interval corners(Index c) const { return {cell_node_offset[c], cell_node_offset[c + 1]}; }
  // Cell c's face corners e, all its faces'.
  Interval face_corners(Index c) const {
    return {cell_face_corner_offset[cell_face_offset[c]],
            cell_face_corner_offset[cell_face_offset[c + 1]]};
  }
  // Cell face j's face corners e.
  Interval cell_face_corners_of(Index j) const {
    return {cell_face_corner_offset[j], cell_face_corner_offset[j + 1]};
  }

  // This rank's cells (Partition), all of them on one rank.
  Interval owned_cells() const {
    return partition ? Interval{partition->owned_first, partition->owned_last}
                     : Interval{0, num_cells()};
  }
  bool owns_cell(Index c) const {
    return !partition || (c >= partition->owned_first && c < partition->owned_last);
  }
  bool internal_node(Index p) const { return !partition || partition->node_internal[p]; }
  bool owns_node(Index p) const { return !partition || partition->node_owned[p]; }
  // Cell c's global index, and the cell count over all ranks.
  std::int64_t global_cell(Index c) const { return partition ? partition->cell_global[c] : c; }
  std::int64_t global_num_cells() const {
    return partition ? partition->global_cells : num_cells();
  }
  // Whether face f is external (an interior face with one local cell).
  bool external_face(Index f) const {
    return face_boundary[f] == kInteriorFace &&
           (face_owner[f] == kNoCell || face_neighbor[f] == kNoCell);
  }
};

// Overwrites the ghost cells' entries of a per-cell array with their
// owners', and the external nodes' entries of a per-node array (Partition's
// halos); nothing on one rank. Collective.
template <class T>
void sync_ghost_cells(const Mesh& m, std::vector<T>& values) {
  if (m.partition) sync::sync_ghosts(m.partition->cells, values);
}
template <class T>
void sync_external_nodes(const Mesh& m, std::vector<T>& values) {
  if (m.partition) sync::sync_ghosts(m.partition->nodes, values);
}

// sync's collectives over the ranks a mesh is split between: those of its
// partition. A mesh with none is whole on this rank (one rank, or a forest
// on this rank alone among several, forest::Forest::Ranks::ThisRank), and
// each is then this rank's alone, whatever the other ranks do.
inline double global_reduce(const Mesh& m, double local, sync::ReduceOp op) {
  return m.partition ? sync::global_reduce(local, op) : local;
}
inline void global_reduce(const Mesh& m, double* values, int count, sync::ReduceOp op) {
  if (m.partition) sync::global_reduce(values, count, op);
}
inline long global_sum(const Mesh& m, long local) {
  return m.partition ? sync::global_sum(local) : local;
}
inline long global_max(const Mesh& m, long local) {
  return m.partition ? sync::global_max(local) : local;
}
inline bool global_any(const Mesh& m, bool local) {
  return m.partition ? sync::global_any(local) : local;
}
inline std::optional<std::string> first_failure(const Mesh& m, std::int64_t key,
                                                const std::string& message) {
  if (m.partition) return sync::first_failure(key, message);
  if (key == sync::kNoFailure) return std::nullopt;
  return message;
}
inline void collectively(const Mesh& m, const std::function<void()>& f) {
  if (m.partition) {
    sync::collectively(f);
  } else {
    f();
  }
}
template <class T>
std::vector<T> all_gather(const Mesh& m, const std::vector<T>& local) {
  return m.partition ? sync::all_gather(local) : local;
}
template <class T>
std::vector<T> gather(const Mesh& m, const std::vector<T>& local) {
  return m.partition ? sync::gather(local) : local;
}

// How the structured box maps to space. Polar: the box's x is the radius r
// (x_min >= 0) and its y the angle theta in degrees, z unchanged; node (r,
// theta, z) goes to (r cos theta, r sin theta, z). The sides keep their tags:
// x_min is the inner surface, x_max the outer, y_min and y_max the radial
// planes theta = y_min and theta = y_max. 0 < y_max - y_min <= 180, and each
// cell spans less than 180 degrees. cos and sin are exact at multiples of 90
// degrees (the planes theta = 0, 90, 180 are exactly the coordinate planes)
// and mirror-symmetric about 45 degrees within each quadrant.
enum class MeshMapping { Cartesian, Polar };

// Uniform nx-by-ny-by-nz hex mesh on [x_min, x_max] x [y_min, y_max] x
// [z_min, z_max]. nz = 1 is the thin-slab "2D" mode. x_nodes, when given,
// replaces the uniform x positions: nx + 1 increasing values from x_min to
// x_max (a mesh graded in x, e.g. LeBlanc's refined layer). mapping then
// maps the nodes (above).
struct StructuredMeshSpec {
  Index nx = 1;
  Index ny = 1;
  Index nz = 1;
  double x_min = 0.0;
  double x_max = 1.0;
  double y_min = 0.0;
  double y_max = 1.0;
  double z_min = 0.0;
  double z_max = 1.0;
  std::vector<double> x_nodes;
  MeshMapping mapping = MeshMapping::Cartesian;
};

// Numbering, with node (i, j, k) at (x_min + i*dx, y_min + j*dy, z_min + k*dz)
// (x_nodes[i] in place of x_min + i*dx when given):
//   - node (i, j, k), 0 <= i <= nx, 0 <= j <= ny, 0 <= k <= nz:
//     k*(ny+1)*(nx+1) + j*(nx+1) + i
//   - cell (i, j, k), 0 <= i < nx, 0 <= j < ny, 0 <= k < nz:
//     k*ny*nx + j*nx + i, a hex of 8 corners (i,j,k), (i+1,j,k), (i+1,j+1,k),
//     (i,j+1,k), then the same four at k+1 (the bottom (-z) quad
//     counter-clockwise seen from +z, then the top), and 6 local faces
//     ordered -x, +x, -y, +y, -z, +z, with the corners
//     {0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 3, 2, 1},
//     {4, 5, 6, 7}, each counter-clockwise seen from outside the cell
//   - x-normal faces first, face (i, j, k) on x = x_i, i <= nx:
//     k*ny*(nx+1) + j*(nx+1) + i
//   - then y-normal faces, face (i, j, k) on y = y_j, j <= ny:
//     Fx + k*(ny+1)*nx + j*nx + i,          Fx = (nx+1)*ny*nz
//   - then z-normal faces, face (i, j, k) on z = z_k, k <= nz:
//     Fx + Fy + k*ny*nx + j*nx + i,         Fy = nx*(ny+1)*nz
//   - an interior face is owned by the lower-indexed of its two cells.
// The polar mapping keeps this numbering, except on the axis (r = x_min = 0):
// there the nodes (0, j, k) of one k are a single node, so the cells at i = 0
// are triangular prisms (corners 0 and 3, and 4 and 7, are the same node) and
// their x_min faces have zero area (the cell and face node lists keep all 8
// and 4 entries, repeats included). Node (0, 0, k) keeps its id, the ids
// (0, j > 0, k) are dropped and the later nodes renumbered in the same order.
// The axis node is on both radial planes, so walls there pin it in x and y.
Mesh generate_structured_mesh(const StructuredMeshSpec& spec);

// Throws std::invalid_argument if spec is not a valid structured mesh: a
// count below 1, x_nodes not nx + 1 values, or a polar box out of range
// (above). generate_structured_mesh checks it.
void check_structured_spec(const StructuredMeshSpec& spec);

// The position of structured node (i, j, k), 0 <= i <= nx, 0 <= j <= ny,
// 0 <= k <= nz, before any perturbation: the generator's, bit for bit (so
// another producer of the same box places its nodes exactly there). On a
// polar axis, every (0, j, k) of one k is at the same point.
Vec3 structured_node_position(const StructuredMeshSpec& spec, Index i, Index j, Index k);

// The same at a point (i, j, k) of the box's lattice coordinates, not
// necessarily integers, 0 <= i <= nx and so on: the mapping of the point a
// fraction of the way across its cell (in x, linear between the two x_nodes
// around it when they are given). At integer coordinates, bit for bit
// structured_node_position. A forest refined at t = 0 places its nodes here
// (decisions.md, "The forest behind Mesh").
Vec3 structured_position(const StructuredMeshSpec& spec, double i, double j, double k);

// Saltzman's skewed mesh (Dukowicz & Meltz 1992; the setup of Maire et al.,
// 2007): each node of a structured mesh moves in x by
//   (y_max - y) sin(pi (x - x_min) / (x_max - x_min)),
// with (x, y) its unperturbed position. On the standard 100x10 mesh of
// [0,1]x[0,0.1] this is x_ij = i dx + (10 - j) dy sin(pi i dx). The domain
// boundary is unchanged (x_min, x_max nodes stay put, the y sides stay
// planar) and every face stays planar, since z does not enter.
void apply_saltzman_skew(Mesh& m, const StructuredMeshSpec& spec);

// The cell corners at each node, for loops that sum over them per node
// (gathers, which threads can run node by node). Stored flat, like the
// limiters' NodeNeighborhoods; built once per run.
//   - Face corners: node p's entries are face_corners[face_offset[p] ..
//     face_offset[p + 1]), each a face corner e (Mesh) of a cell c, c in
//     face_corner_cells at the same position, with
//     cell_nodes[cell_face_corners[e]] == p, in the order a loop over c, then
//     its face corners, visits them, so a gather adds them in the order a
//     scatter over the cells does. A hex corner is on three faces, and on a
//     polar axis prism two corners of one cell are the same node, so this is
//     not one entry per corner.
//   - Corners: node p's entries are corners[corner_offset[p] ..
//     corner_offset[p + 1]), each a corner g with cell_nodes[g] == p, in
//     increasing order (a loop over c, then its corners).
//   - order: every internal node (Partition; every node on one rank) once,
//     in the order a loop over c, then its corners first reaches it: the
//     nodes whose gathers are complete, which a solve visits. A gather may
//     visit the nodes in any order, its sums being per node; in this one,
//     the cells it reads stay close together in memory (the node numbering
//     is by layers in z, so on a thin mesh consecutive nodes would take
//     turns over the whole mesh's cells).
struct NodeCorners {
  std::vector<Index> face_offset;
  std::vector<Index> face_corners;
  std::vector<Index> face_corner_cells;
  std::vector<Index> corner_offset;
  std::vector<Index> corners;
  std::vector<Index> order;
};
// Throws std::invalid_argument if a cell has more than kMaxCellNodes nodes.
NodeCorners node_corners(const Mesh& m);

// Nodal face area vectors S_pf n_pf of face f (Colaïtis, Guisset & Breil,
// SSRN 5167115, Eq. 5, after Georges, Breil & Maire [29]). The face is split
// into triangles tr = (p*_f, p, p+) around its barycenter p*_f, and node p gets
//   S_pf n_pf = 1/3 [ sum_{tr in T(f,p)} S_tr n_tr
//                     + 1/N_f sum_{tr in T(f)} S_tr n_tr ],
// with N_f the number of face nodes; the entries sum to the face area vector.
// Entry n belongs to node face_nodes_of(f)[n], and out has room for N_f.
// Vectors point out of the owner cell; the neighbor cell uses their
// negatives.
void face_area_vectors(const Mesh& m, Index f, Vec3* out);
// The same, returned (allocates; for set-up code and tests).
std::vector<Vec3> face_area_vectors(const Mesh& m, Index f);

}  // namespace hydro::mesh
