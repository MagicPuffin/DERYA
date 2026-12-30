#pragma once

#include <vector>

#include "bc.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "remap.hpp"

namespace hydro::amr {

// Regridding of a Lagrangian forest mesh (Colaïtis, Guisset & Breil, SSRN
// 5167115, Sec. 5.1-5.2 and 5.4, one material): refinement and
// coarsening of the forest's leaves, the nodes placed and preprocessed so
// that the meshes before and after tile the same volume, and the state
// remapped onto the new cells conserving mass, momentum and total energy.
// See decisions.md, "AMR".

using lagrangian::Vec3;
using mesh::Index;

// What one regrid did.
struct RegridStats {
  long refined = 0;    // old cells refined, each into 8
  long coarsened = 0;  // families of 8 coarsened, each into 1
  // Families whose coarsening was refused: their coarse cell, or a cell whose
  // nodes the preprocessing moved for them, would be tangled (guarded
  // coarsening, decisions.md, "v0.4 setups"). They stay as they were.
  long refused = 0;
  // Refined cells whose children took the first-order values: at second
  // order a child's density or internal energy left the bounds (regrid).
  long first_order = 0;
  // Old cells the flow had left non-star whose nodes the preprocessing would
  // have moved: the flags around each were dropped (regrid), counted once
  // per time the adaptation was redone for it.
  long held = 0;
  long moved_nodes = 0;   // nodes the preprocessing moved
  int ale_substeps = 0;   // remaps of the preprocessing (0 if no node moved)
};

// A cell is valid for the remap when every tetrahedron (x, p, p+, p*_f) of
// its face triangles about its volume centroid x has positive volume (it is
// star-shaped about x; remap::cell_geometry's split, here at positions x of
// m's nodes).
bool cell_is_valid(const mesh::Mesh& m, const remap::Positions& x, Index c);

// One regrid of s, on the mesh of forest's leaves, by flag (one per leaf, in
// leaf order: +1 refine, -1 coarsen, 0 keep; Forest::adapt, which balances).
// fm is the topology Forest::mesh gave for these leaves (cell levels,
// origins and node lattice points; its mesh is not read: s.mesh is that mesh
// with its nodes where the flow moved them). node_velocity is the last
// step's V_p, one per node, or empty. The points of a cell's lattice are
// found by their canonical lattice points (Forest::canonical), so across
// the sides blocks share too; the new mesh's topology is Forest::mesh()'s,
// every node then placed as below.
//
// Sec. 5.1, preprocessing of the old mesh, positions only:
//   - Alg. 2: for each coarsened family, coarse level by coarse level from
//     the coarsest, the old nodes at its coarse cell's 12 edge midpoints, 6
//     face centers and center are moved to the means of the coarse cell's
//     corners around them (2, 4 and 8);
//   - item 3, extended (our choice): every octant face of an old cell not
//     coarsened whose node set the regrid changes (a node added or removed
//     on its edges or at its center), and which is not split against four
//     finer cells, has its edge-hanging nodes moved to their edges'
//     midpoints. The paper asks it of a refined cell's faces; a face that
//     only gains or loses an edge-hanging node needs it too (Eq. 23 holds
//     only when all of them are at midpoints). Cell level by cell level
//     from the coarsest (Task 40; was cell order): a cell's corner can be
//     the edge midpoint of a coarser cell, which then moves it first, so
//     every moved node ends at the midpoint of its edge's final ends.
// The state follows by remap::remap at `order` (skipped when no node moves).
// Then the new mesh (Forest::mesh) with Alg. 1's positions: a node that was
// an old node keeps its (preprocessed) position; a new one, at a point of a
// refined parent's 3x3x3 lattice, takes the mean of the parent's corners
// around it (an edge's 2, a face's 4, all 8). So each refined parent's
// children, each coarsened family's coarse cell and each kept cell have the
// volume of what they replace, to round-off (Eqs. 19-23).
//
// Guarded coarsening (our choice of test): a family is refused if its
// coarse cell, or an old cell whose nodes its Alg. 2 moved, is not
// cell_is_valid; the adaptation is then redone without it, until none is
// refused. Refinement is not guarded. Held regrid (our choice): an old cell
// that the flow has left non-star (not cell_is_valid at its old positions)
// cannot be swept from, so if the preprocessing would move one of its nodes,
// every flag within 2 node neighborhoods of it is dropped (3, 4, ... if it
// comes back, at most 8) and the adaptation redone. A kept cell that the
// regrid leaves as it was is not checked.
//
// Sec. 5.2, the AMR remap, on the remap's quantities (m, m V, m eps,
// m |V|^2 / 2; remap::reconstruct of the preprocessed state):
//   - a kept cell keeps its quantities;
//   - a coarsened cell takes the sum of its children's (Eq. 25);
//   - a refined cell's children d take, at first order, the parent's
//     quantities times V_d / sum V_d; at second order plus V_d g . (C_d -
//     C), g the parent's limited gradients, C_d the child's volume centroid
//     and C the children's volume-weighted mean centroid (the parent's, to
//     round-off; Eq. 24 with Eq. 11), so that the children's sum is the
//     parent's to round-off. Our choice: if a child's density or corrected
//     internal energy per unit volume (Eq. 26) leaves the range of the old
//     values over C(P(c)) (widened by 1e-12 of its scale), all 8 children
//     take the first-order values (RegridStats::first_order).
// The velocity is the new momentum over the new mass, the total energy
// (m eps + m |V|^2 / 2) / m: Eq. 26's correction, so total energy is
// conserved. A new node's V_p is the same mean of its parent's corners'
// as its position; other nodes keep theirs.
//
// On several ranks (mesh::Partition) flag holds this rank's leaves' flags
// (Forest::adapt); every decision above is the one rank's: each rank
// decides for its own cells (a ghost's flags, moves, guard and AMR remap
// are its owner's), the moves of each Alg. 2 and item 3 level and every
// new node's position and velocity reach the ranks holding them as
// external nodes, a family blamed for a tangled cell is reported to its
// rank, the held regrid's rings spread one neighborhood per round, and the
// counts and errors are over all ranks. Leaves keep their ranks:
// repartition follows. Collective.
//
// On return, forest, fm (its mesh left empty), s and node_velocity are the
// new ones. If the adaptation changes nothing, nothing is touched. Throws
// std::runtime_error if a refined or changed kept cell of the new mesh, or an
// old cell whose nodes only item 3 moved, is not valid, or if a regrid
// cannot be held off a non-star cell (the preprocessing
// remap's own errors pass through), and std::invalid_argument on bad flags
// (Forest::adapt) or sizes, or an order other than 1 or 2.
RegridStats regrid(forest::Forest& forest, forest::ForestMesh& fm, lagrangian::HydroState& s,
                   std::vector<Vec3>& node_velocity, std::vector<int> flag,
                   const bc::BoundarySet& bcs, int order);

// After a regrid on several ranks (paper Sec. 4.1.2): the leaves
// repartitioned evenly, families of 8 on one rank (Forest::partition), each
// cell's state and its nodes' positions and velocities (node_velocity, one
// per node, or empty) carried to its new rank, the mesh rebuilt
// (Forest::mesh(), its nodes placed by what they carry; fm as regrid's, its
// mesh left empty) and the ghosts and external nodes synced. Nothing changes
// but the split between ranks. Collective; on one rank, nothing is done.
void repartition(forest::Forest& forest, forest::ForestMesh& fm, lagrangian::HydroState& s,
                 std::vector<Vec3>& node_velocity);

}  // namespace hydro::amr
