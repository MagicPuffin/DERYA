#pragma once

#include <array>
#include <vector>

#include "bc.hpp"
#include "hydro.hpp"
#include "mesh.hpp"

namespace hydro::remap {

// Single-material swept-face remap (Colaïtis, Guisset & Breil, SSRN 5167115,
// Sec. 3.2 and 3.4-3.7, with one material): a state on its mesh moved onto
// other positions of the same nodes, conserving mass, momentum and total
// energy. See decisions.md, "Remap".
//
// Each face f is split, as in Eq. 5, into the triangles (p, p+, p*_f) of its
// consecutive nodes and its center p*_f (the mean of its nodes); triangle k
// of face f is (face_nodes_of(f)[k], face_nodes_of(f)[k + 1], p*_f), stored
// at face_node_offset[f] + k (one per face node, like the nodal face area
// vectors). Its orientation is the owner's: the normal points out of the
// owner cell.

using lagrangian::Vec3;
using mesh::Index;

// Node positions, one entry per mesh node.
struct Positions {
  std::vector<double> x, y, z;
};
Positions positions(const mesh::Mesh& m);

// The face-split cells' volumes and volume centroids (the cell as the union
// of the tetrahedra (x_c, p, p+, p*_f) over its face triangles, x_c the mean
// of its nodes). The volume is the Lagrangian scheme's (lagrangian::
// cell_volume), summed another way.
struct CellGeometry {
  std::vector<double> volume;
  std::vector<Vec3> centroid;
};
CellGeometry cell_geometry(const mesh::Mesh& m);

// Signed volume swept by each face triangle (indexed as above) when the
// nodes move from m's positions to `to`: the volume of the region between
// the triangle's old and new positions, its three sides the bilinear
// surfaces between the old and new edges (each taken as the mean of its two
// triangulations, the same from either side). Positive when the triangle
// moves out of the face's owner, which then gains that volume. Over the
// triangles of a cell's faces (with the neighbor's sign reversed), they sum
// to the change of the cell's volume, to round-off. A face none of whose
// nodes move sweeps exactly zero.
std::vector<double> swept_volumes(const mesh::Mesh& m, const Positions& to);

// Least-squares gradient of a cell field (one value per cell, at its volume
// centroid, cell_geometry) on the nodal stencil C(P(c)) (paper Sec. 3.2,
// after [29]): minimizes sum w (value_c' - value_c - g . (x_c' - x_c))^2 over
// the stencil's members c' != c, w = 1 / |x_c' - x_c|^2. At symmetry and
// piston walls of bcs the stencil has ghost cells: the mirror images of the
// c' in C(P(c)) across each set of walls on which c and c' share a node (a
// scalar's image keeps its value). On a forest mesh the cells coarser than c
// (a lower Mesh::cell_level) are left out, with their images (our choice,
// decisions.md "Remap"): a coarser cell's centroid lies off c's axes, so a
// fit through it would turn the curvature of a field varying along one axis
// into a gradient across it, and the layers of a thin slab would part. c's
// siblings, or their children, span every direction. Directions in which the
// stencil has no extent get no gradient: the normal matrix is inverted on
// its range, eigenvalues below 1e-12 of the largest dropped. Exact for a
// linear field whose gradient is parallel to every wall a cell touches (any
// linear field away from walls).
std::vector<Vec3> least_squares_gradients(const mesh::Mesh& m, const bc::BoundarySet& bcs,
                                          const std::vector<double>& value,
                                          const lagrangian::NodeNeighborhoods& neighborhoods);
// The same for a vector field (a velocity), one fit per component on one
// normal matrix: result[c][i][j] = dV_i/dx_j, as lagrangian::cell_gradients.
// A ghost image's vector is reflected across its walls, as the momentum's in
// reconstruct.
std::vector<lagrangian::Mat3> least_squares_gradients(
    const mesh::Mesh& m, const bc::BoundarySet& bcs, const std::vector<Vec3>& value,
    const lagrangian::NodeNeighborhoods& neighborhoods);

// The remapped quantities (Sec. 3.4), per cell: mass, momentum m V,
// internal energy m eps and kinetic energy m |V|^2 / 2.
inline constexpr int kQuantities = 6;
enum Quantity { kMass = 0, kMomentumX, kMomentumY, kMomentumZ, kInternal, kKinetic };
using Values = std::array<double, kQuantities>;
using Gradients = std::array<Vec3, kQuantities>;

// The remap's reconstruction of a state on its mesh: each cell's geometry
// (cell_geometry), its quantities (total) and their values per unit volume
// (per_volume = total / volume), and at second order the gradients of the
// per-volume values, least squares (least_squares_gradients, the momentum's
// ghost images reflected) times their Barth-Jespersen factors (controls over
// C(P(c)) and its ghosts, the coarser cells included; extrapolations at the
// cell's nodes, reference the cell's value). At first order, gradient is
// empty. The reconstruction of quantity q in cell c is per_volume[c][q] +
// gradient[c][q] . (x - geometry.centroid[c]). neighborhoods are
// node_neighborhoods(s.mesh). Throws std::invalid_argument on an order other
// than 1 or 2.
struct Reconstruction {
  CellGeometry geometry;
  std::vector<Values> total;
  std::vector<Values> per_volume;
  std::vector<Gradients> gradient;
};
Reconstruction reconstruct(const lagrangian::HydroState& s, const bc::BoundarySet& bcs, int order,
                           const lagrangian::NodeNeighborhoods& neighborhoods);

// What one remap did.
struct RemapStats {
  // Remaps the move was split into (the ALE CFL, below).
  int substeps = 0;
  // Over all substeps: faces with a non-zero second-order correction that
  // the FCR cut (a coefficient below 1); cells whose mass, momentum and
  // kinetic-energy corrections Eq. 18's lower bound cut (the kinetic energy
  // the momentum projection loses breaking it alone, see remap); and cells
  // that their neighbors' lesser coefficients still put below that bound,
  // whose coefficient was zeroed.
  long limited_faces = 0;
  long energy_limited_cells = 0;
  long zeroed_cells = 0;
};

// Remaps s from its mesh's node positions onto `to` (same nodes), at first or
// second order, and moves the mesh there. Sec. 3.4: the masses, momenta
// m V, internal energies m eps and kinetic energies m |V|^2 / 2 are
// remapped; the velocity is the new momentum over the new mass and the
// total energy the sum of the two new energies over the new mass (Eq. 17:
// the internal energy is corrected by the kinetic energy that the
// projection of momentum loses).
//   - A triangle sweeping volume V takes V times its donor's value per unit
//     volume (Eq. 10): the face's neighbor if V > 0 (the owner gains), else
//     the owner. Wall faces (symmetry, piston) sweep nothing; on the other
//     boundary faces the owner is the donor either way.
//   - Second order (Eq. 11): plus V chi_c' g_c' . (C - x_c'), with g_c' the
//     least-squares gradient of the donor's value per unit volume (the
//     momentum's ghost images reflected), chi_c' its Barth-Jespersen factor
//     (controls over C(P(c')) and its ghosts, the coarser cells included;
//     extrapolations at c''s nodes), x_c' its centroid and C the centroid of
//     the surrogate prism (Sec. 3.3): the tetrahedron (p, p+, p*_f, x_c')
//     cut parallel to the triangle so that the part next to the triangle has
//     volume |V|.
//   - Flux correction (Sec. 3.6-3.7): each face's second-order corrections
//     are scaled by two coefficients in [0, 1], each the lesser of its two
//     cells' (decisions.md, "FCR"). theta, on the mass, momentum and
//     kinetic energy, keeps a cell's density within the range of the old
//     densities over C(P(c)) whatever its neighbors' coefficients are, and
//     its corrected internal energy E + H at first-order E (H the kinetic
//     energy the momentum projection loses, Eq. 17) at least the old
//     values' minimum per unit volume (Eq. 18's quadratic); a cell that the
//     mixed coefficients still put below it gets 0, until none does. phi,
//     on the internal energy E, keeps E at most the old values' maximum
//     (first order always does; E + H need not) and E + H at least their
//     minimum, whatever the neighbors' coefficients are. Each bound holds
//     at first order.
//   - The ALE CFL (Sec. 3.5): a triangle's surrogate prism exists when |V|
//     is below its tetrahedron's volume, which also keeps every cell's
//     first-order update convex. Where one is not, the move is split into
//     substeps (the positions interpolated linearly), halved until each
//     fits.
// neighborhoods are node_neighborhoods(s.mesh). Throws std::runtime_error if
// a move still does not fit at 1/1024 of itself (a tangled or non-star cell),
// and std::invalid_argument on positions of the wrong size or an order
// other than 1 or 2.
RemapStats remap(lagrangian::HydroState& s, const Positions& to, const bc::BoundarySet& bcs,
                 int order, const lagrangian::NodeNeighborhoods& neighborhoods);

}  // namespace hydro::remap
