// The v0.5 meshes as forests of blocks (decisions.md, "v0.5 setups"): the
// paper's eighth sphere (Sec. 6.4, Figs. 3 and 27) and Georges' eighth shell
// (thesis Sec. 3.6, Fig. 3.16), with the mapping decided in Task 48.
#pragma once

#include <vector>

#include "forest.hpp"

namespace hydro::forest {

// The layouts' boundary tags (mesh::Mesh::face_boundary, the bc::BoundarySet
// index): the planes x, y, z = 0 in a box's minimum sides' slots, the outer
// sphere in x_max's and the shell's inner sphere in y_max's.
inline constexpr int kPlaneX = 0;
inline constexpr int kOuter = 1;
inline constexpr int kPlaneY = 2;
inline constexpr int kInner = 3;
inline constexpr int kPlaneZ = 4;

// A forest's blocks and the level each block's trees are refined to at t = 0,
// per block by brick position (i + n0 (j + n1 k), n the block's trees).
struct BlockLayout {
  std::vector<Block> blocks;
  std::vector<std::vector<int>> level;
};

// The eighth sphere r <= radius, x, y, z >= 0: the paper's four blocks (Fig.
// 3), the cube [0, a]^3 (a = radius / 20, one tree) and three sectors on its
// faces x, y, z = a out to the sphere, each a radial stack of 5 trees. The
// sector of axis s has its lattice x along that axis, y and z along the next
// two axes cyclically (x, y, z, x, ...), so every block is right-handed and
// a cyclic permutation of space takes each sector to the next. The three
// sectors meet along the ray x = y = z from the cube's corner (a, a, a), 3
// cells around each of its edges; so do the cube and two sectors along the
// cube's 3 edges at that corner. Resolution k (cells along a radius = 20
// 2^k, 64 2^k per great circle; the paper's 20 x 64, 40 x 128, 80 x 256 at
// k = 0, 1, 2): the cube at level k, the sectors' layers at k, k + 1, k + 2,
// k + 2, k + 3 outward (Fig. 27(a); 1 + 1 + 2 + 4 + 4 + 8 = 20 cells along a
// radius at k = 0), 1948 8^k cells.
//
// The mapping (Task 48), a node at radial coordinate s in [0, 20] base cells
// (the cube 1 cell, the layers' boundaries at s = 1, 2, 4, 8, 12, 20):
//   - the cube: uniform, a (u, v, w) for its lattice point (u, v, w) in [0, 1];
//   - a sector beyond s = 4 (r >= 0.2 radius, 16 of the 20 cells): spherical
//     shells r = s a, the direction (1, t(v), t(w)) / |.| in the sector's axes,
//     t(v) = tan(pi v / 4) for its lattice point (v, w) in [0, 1] across it
//     (equiangular: equal angles along its sides, 16 2^k cells per quarter
//     great circle on the sphere);
//   - between the cube's face (s = 1) and the sphere s = 4: the straight line
//     from the cube's point a (1, v, w) to that sphere's point at the same
//     (v, w), uniform in s, (4 - |(1, 1, 1)|) / 3 = 0.756 a apart along the
//     junction ray, a on the axes.
// Spherical from s = 4 (decided by Luca, Task 48), so a blast from the
// origin crosses spherical layers sooner: a blend out to s = 8 bulged 10%
// along the diagonal at s = 4, and Sedov's L1 was 8-9% larger on it. The
// worst cell is unchanged (edge ratio 0.425, in the layer s in [8, 12]);
// from s = 2 the first layer would thin to 0.27 a at the cube's corner.
// Each permutation of x, y, z maps the nodes onto themselves bit for bit (the
// sectors share one formula, symmetric in v and w). Tags: kPlaneX, kPlaneY,
// kPlaneZ, kOuter. Throws std::invalid_argument unless radius > 0 and cells
// is 20 2^k with k + 3 <= P8EST_QMAXLEVEL.
BlockLayout eighth_sphere(double radius, int cells);

// The eighth shell r_inner <= r <= r_outer, x, y, z >= 0: the eighth sphere's
// three sectors without the cube (the thesis's "three identically deformed
// cubes"), meeting along the ray x = y = z, 3 cells around each of its edges.
// cells = n along a radius, 2n by 2n across each sector (4n per quarter great
// circle, the thesis's n x 4n), 12 n^3 cells; each sector n / 2^k x 2n / 2^k
// x 2n / 2^k trees at level k, 2^k the largest power of 2 dividing n (at most
// P8EST_QMAXLEVEL). The mapping: radii uniform from r_inner to r_outer, the
// directions the eighth sphere's beyond s = 4 (equiangular). Tags: kPlaneX,
// kPlaneY, kPlaneZ, kInner, kOuter. Throws std::invalid_argument unless 0 <
// r_inner < r_outer and cells >= 1.
BlockLayout eighth_shell(double r_inner, double r_outer, int cells);

// The forest of a layout, each tree refined to its level. Collective (on
// Ranks::All, the leaves left where p4est's refinement puts them: call
// Forest::partition to spread them).
Forest make_forest(const BlockLayout& layout, Forest::Ranks ranks = Forest::Ranks::All);

}  // namespace hydro::forest
