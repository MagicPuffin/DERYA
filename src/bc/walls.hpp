#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "bc.hpp"
#include "mesh.hpp"

namespace hydro::bc {

// The mirror images of a cell stencil across plane walls: the cells that
// the full domain, of which the mesh is one symmetric part, would have on
// the other side. Shared by the remap's stencils (Symmetry and Piston walls)
// and the SP-V velocity limiter's controls (Symmetry walls); decisions.md,
// "Limiter: SP-V". Each wall side is one plane (walls go on planes only,
// deck_format.md).

// The walls of a mesh: per node, a bit per wall side it lies on; per wall
// side, its plane (unit normal, a point). The normal of a side of zero area
// (a polar mesh's axis) is zero, so its images are the cells themselves.
struct Walls {
  std::vector<unsigned> node_mask;
  std::array<Vec3, mesh::kNumSides> normal{};
  std::array<Vec3, mesh::kNumSides> point{};
};

// The boundary types find_walls takes as walls.
enum class WallTypes { Symmetry, SymmetryAndPiston };

// Whether face f is on a wall of those types.
bool is_wall(const mesh::Mesh& m, const BoundarySet& bcs, mesh::Index f, WallTypes types);

// The walls at the mesh's current geometry. Collective; the planes are the
// same, bit for bit, on any number of ranks. The plane of a Symmetry side
// stays where it is during a run (its nodes slide on it), and the mask
// changes only with the connectivity.
Walls find_walls(const mesh::Mesh& m, const BoundarySet& bcs, WallTypes types);

// The mirror image of a point and of a vector across the walls in mask.
Vec3 reflect_point(Vec3 x, unsigned mask, const Walls& w);
Vec3 reflect_vector(Vec3 v, unsigned mask, const Walls& w);

// The walls cell c has a node on, as a mask.
unsigned cell_wall_mask(const mesh::Mesh& m, const Walls& w, mesh::Index c);

// The sets S of walls across which cell n has a mirror image that shares a
// node with cell c: those such that c and n share a node lying on every wall
// of S. Bit S of the result is set for the set of walls with mask S (never
// bit 0, the empty set).
std::uint64_t image_sets(const mesh::Mesh& m, const Walls& w, mesh::Index c, mesh::Index n);

}  // namespace hydro::bc
