#include "layouts.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace hydro::forest {

namespace {

constexpr double kQuarterPi = 0.78539816339744830962;

// The equiangular coordinate tan(pi v / 4) of v in [0, 1]: 0 and 1 exactly at
// the ends (std::tan(pi / 4) is 1 - 2^-53).
double equiangular(double v) { return v == 1.0 ? 1.0 : std::tan(kQuarterPi * v); }

// The point at radius r in the direction (1, a, b) / |(1, a, b)|, in a
// sector's axes. (a, b) and (b, a) give the same numbers swapped, and a = 1
// a second number equal to the first, bit for bit.
mesh::Vec3 on_sphere(double r, double a, double b) {
  const double scale = r / std::sqrt(1.0 + (a * a + b * b));
  return {scale, scale * a, scale * b};
}

// A point of the sector of space axis s (its lattice x along s, y and z
// along s + 1 and s + 2, cyclically), p in its axes, in space.
mesh::Vec3 to_space(int s, const mesh::Vec3& p) {
  mesh::Vec3 x;
  for (int d = 0; d < 3; ++d) x[(s + d) % 3] = p[d];
  return x;
}

// The corner names: a point of the cube's corners or of a sphere by the axes
// along which it is off the planes (bits 1, 2, 4 for x, y, z), plus 8 on the
// outer sphere; the cube's corner k is name k. Sector s's corner k: on its
// inner side (the cube's face or the inner sphere) for k & 1 = 0, else the
// outer sphere, off its own axis's plane, off those of axes s + 1 and s + 2
// as bits 1 and 2 of k.
std::array<std::int64_t, 8> sector_corners(int s) {
  std::array<std::int64_t, 8> c{};
  for (int k = 0; k < 8; ++k) {
    const int bits = 1 << s | ((k >> 1) & 1) << ((s + 1) % 3) | ((k >> 2) & 1) << ((s + 2) % 3);
    c[k] = 8 * (k & 1) + bits;
  }
  return c;
}

// Sector s's side tags: its inner and outer sides, the planes of axes s + 1
// and s + 2 on its lattice's -y and -z sides; +y and +z are glued to the
// other sectors (their tags unused).
std::array<int, 6> sector_tags(int s) {
  constexpr std::array<int, 3> kPlane = {kPlaneX, kPlaneY, kPlaneZ};
  return {kInner, kOuter, kPlane[(s + 1) % 3], kOuter, kPlane[(s + 2) % 3], kOuter};
}

}  // namespace

BlockLayout eighth_sphere(double radius, int cells) {
  if (!(radius > 0.0)) throw std::invalid_argument("eighth_sphere: the radius must be > 0");
  int k = 0;
  while (k + 3 < kMaxLevel && (20 << k) < cells) ++k;
  if (cells != (20 << k)) {
    throw std::invalid_argument("eighth_sphere: cells along a radius must be 20 2^k, k <= " +
                                std::to_string(kMaxLevel - 3) + " (" + std::to_string(cells) + ")");
  }
  // The layers' boundaries in base cells along a radius, the cube's face at
  // s = 1, and where they become spherical.
  constexpr std::array<double, 6> kLayer = {1.0, 2.0, 4.0, 8.0, 12.0, 20.0};
  constexpr double kSpherical = 4.0;
  const double a = radius * (1.0 / 20.0);
  BlockLayout layout;
  Block cube;
  cube.position = [a](const mesh::Vec3& u) { return mesh::Vec3{a * u[0], a * u[1], a * u[2]}; };
  cube.side_tag = {kPlaneX, kOuter, kPlaneY, kOuter, kPlaneZ, kOuter};  // +x, +y, +z glued
  layout.blocks.push_back(cube);
  layout.level.push_back({k});
  for (int s = 0; s < 3; ++s) {
    Block sector;
    sector.trees = {5, 1, 1};
    sector.corners = sector_corners(s);
    sector.side_tag = sector_tags(s);
    sector.position = [a, radius, s, kLayer](const mesh::Vec3& u) {
      // The radial coordinate in base cells.
      const int layer = std::min(static_cast<int>(u[0]), 4);
      const double rho = kLayer[layer] + (u[0] - layer) * (kLayer[layer + 1] - kLayer[layer]);
      const double tv = equiangular(u[1]), tw = equiangular(u[2]);
      if (rho >= kSpherical) return to_space(s, on_sphere(radius * (rho / 20.0), tv, tw));
      // From the cube's face to the sphere r = 4 a along a straight line, mu
      // in [0, 1] along it, each component in one formula (the symmetry).
      const double mu = (rho - 1.0) / (kSpherical - 1.0);
      const mesh::Vec3 cube_point = {a, a * u[1], a * u[2]};
      const mesh::Vec3 sphere_point = on_sphere(radius * (kSpherical / 20.0), tv, tw);
      mesh::Vec3 p;
      for (int d = 0; d < 3; ++d) p[d] = (1.0 - mu) * cube_point[d] + mu * sphere_point[d];
      return to_space(s, p);
    };
    layout.blocks.push_back(sector);
    layout.level.push_back({k, k + 1, k + 2, k + 2, k + 3});
  }
  return layout;
}

BlockLayout eighth_shell(double r_inner, double r_outer, int cells) {
  if (!(r_inner > 0.0 && r_outer > r_inner)) {
    throw std::invalid_argument("eighth_shell: the radii must be 0 < r_inner < r_outer");
  }
  if (cells < 1) throw std::invalid_argument("eighth_shell: cells along a radius must be >= 1");
  int k = 0;
  while (k < kMaxLevel && cells % (2 << k) == 0) ++k;
  const int radial = cells >> k, across = (2 * cells) >> k;
  BlockLayout layout;
  for (int s = 0; s < 3; ++s) {
    Block sector;
    sector.trees = {radial, across, across};
    sector.corners = sector_corners(s);
    sector.side_tag = sector_tags(s);
    sector.position = [r_inner, r_outer, radial, across, s](const mesh::Vec3& u) {
      const double sigma = u[0] / radial;
      const double r = (1.0 - sigma) * r_inner + sigma * r_outer;
      return to_space(s, on_sphere(r, equiangular(u[1] / across), equiangular(u[2] / across)));
    };
    layout.blocks.push_back(sector);
    layout.level.emplace_back(static_cast<std::size_t>(radial) * across * across, k);
  }
  return layout;
}

Forest make_forest(const BlockLayout& layout, Forest::Ranks ranks) {
  Forest forest(layout.blocks, ranks);
  std::vector<int> level(static_cast<std::size_t>(forest.num_trees()), 0);
  for (int b = 0; b < forest.num_blocks(); ++b) {
    const std::array<int, 3>& n = layout.blocks[b].trees;
    for (int z = 0; z < n[2]; ++z) {
      for (int y = 0; y < n[1]; ++y) {
        for (int x = 0; x < n[0]; ++x) {
          level[static_cast<std::size_t>(forest.tree_at(b, x, y, z))] =
              layout.level[b][static_cast<std::size_t>(x + n[0] * (y + n[1] * z))];
        }
      }
    }
  }
  forest.refine_trees(level);
  return forest;
}

}  // namespace hydro::forest
