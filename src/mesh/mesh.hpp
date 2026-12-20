#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace hydro::mesh {

// Local entity index. Plain integer for now; the local-index-plus-ghost-flag
// addressing arrives with ghosts, at v0.4.
using Index = std::int32_t;

// Face neighbor of a boundary face.
inline constexpr Index kNoCell = -1;

// face_boundary of an interior face.
inline constexpr int kInteriorFace = -1;

// Point or vector in 3D.
using Vec3 = std::array<double, 3>;

inline constexpr int kNodesPerCell = 8;
inline constexpr int kFacesPerCell = 6;
inline constexpr int kNodesPerFace = 4;

// Local face l of a hex, as local corner indices (positions in cell_nodes).
// Faces are ordered -x, +x, -y, +y, -z, +z; each face's nodes follow the
// right-hand rule with the normal pointing out of the cell.
inline constexpr std::array<std::array<int, kNodesPerFace>, kFacesPerCell>
    kHexFaceNodes = {{
        {0, 4, 7, 3},  // -x
        {1, 2, 6, 5},  // +x
        {0, 1, 5, 4},  // -y
        {3, 7, 6, 2},  // +y
        {0, 3, 2, 1},  // -z
        {4, 5, 6, 7},  // +z
    }};

// 3D unstructured hexahedral mesh: node coordinates (SoA) plus connectivity.
// "2D" problems run as a one-cell-thick slab (nz = 1), see decisions.md.
//
// Conventions (the structured generator and everything downstream rely on
// these):
//   - cell_nodes lists a hex's 8 corners: the bottom (-z) quad
//     counter-clockwise seen from +z, then the top quad in the same order.
//   - cell_faces[l] is the face on local face l of kHexFaceNodes.
//   - Every face has an owner cell; face_nodes is ordered so the right-hand
//     normal points out of the owner, into the neighbor. Boundary faces have
//     neighbor kNoCell.
//   - face_boundary is the domain side of a boundary face, numbered like the
//     local faces of kHexFaceNodes (-x, +x, -y, +y, -z, +z), and kInteriorFace
//     for an interior face.
struct Mesh {
  std::vector<double> node_x;
  std::vector<double> node_y;
  std::vector<double> node_z;

  std::vector<std::array<Index, kNodesPerCell>> cell_nodes;
  std::vector<std::array<Index, kFacesPerCell>> cell_faces;

  std::vector<std::array<Index, kNodesPerFace>> face_nodes;
  std::vector<Index> face_owner;
  std::vector<Index> face_neighbor;
  std::vector<int> face_boundary;

  Index num_nodes() const { return static_cast<Index>(node_x.size()); }
  Index num_cells() const { return static_cast<Index>(cell_nodes.size()); }
  Index num_faces() const { return static_cast<Index>(face_nodes.size()); }
};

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
//     k*ny*nx + j*nx + i, corners (i,j,k), (i+1,j,k), (i+1,j+1,k), (i,j+1,k),
//     then the same four at k+1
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
// their x_min faces have zero area. Node (0, 0, k) keeps its id, the ids
// (0, j > 0, k) are dropped and the later nodes renumbered in the same order.
// The axis node is on both radial planes, so walls there pin it in x and y.
Mesh generate_structured_mesh(const StructuredMeshSpec& spec);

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
//     face_offset[p + 1]), each (cell c, local face l, face node n) with
//     cell_nodes[c][kHexFaceNodes[l][n]] == p, packed as
//     c * kFaceCornersPerCell + l * kNodesPerFace + n, in the order a loop
//     over c, then l, then n visits them, so a gather adds them in the order
//     a scatter over the cells does. A corner is on three faces, and on a
//     polar axis prism two corners of one cell are the same node, so this is
//     not one entry per (c, corner).
//   - Corners: node p's entries are corners[corner_offset[p] ..
//     corner_offset[p + 1]), each (cell c, local corner k) with
//     cell_nodes[c][k] == p, packed as c * kNodesPerCell + k, in (c, k)
//     order.
//   - order: every node once, in the order a loop over c, then k first
//     reaches it. A gather may visit the nodes in any order, its sums being
//     per node; in this one, the cells it reads stay close together in
//     memory (the node numbering is by layers in z, so on a thin mesh
//     consecutive nodes would take turns over the whole mesh's cells).
inline constexpr int kFaceCornersPerCell = kFacesPerCell * kNodesPerFace;
struct NodeCorners {
  std::vector<Index> face_offset;
  std::vector<Index> face_corners;
  std::vector<Index> corner_offset;
  std::vector<Index> corners;
  std::vector<Index> order;
};
// Throws std::invalid_argument if the packed entries overflow Index.
NodeCorners node_corners(const Mesh& m);

// Nodal face area vectors S_pf n_pf of face f (Colaïtis, Guisset & Breil,
// SSRN 5167115, Eq. 5, after Georges, Breil & Maire [29]). The face is split
// into triangles tr = (p*_f, p, p+) around its barycenter p*_f, and node p gets
//   S_pf n_pf = 1/3 [ sum_{tr in T(f,p)} S_tr n_tr
//                     + 1/N_f sum_{tr in T(f)} S_tr n_tr ],
// with N_f the number of face nodes; the entries sum to the face area vector.
// Entry n belongs to node face_nodes[f][n]. Vectors point out of the owner
// cell; the neighbor cell uses their negatives.
std::array<Vec3, kNodesPerFace> face_area_vectors(const Mesh& m, Index f);

}  // namespace hydro::mesh
