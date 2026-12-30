// Multi-block forests for the tests (Task 47; forest::Block): two cubes
// glued with a rotation, the brick [0, 2] x [0, 1] x [0, 1] in two blocks;
// and a three-block quarter disc, the eighth sphere's 2D analogue
// (decisions.md, "v0.5 setups"). Shared by the forest and MPI tests.
#pragma once

#include <array>
#include <cmath>
#include <vector>

#include "forest.hpp"
#include "mesh.hpp"

namespace hydro::test {

// A rotation of the cube onto itself: lattice axis a along space's axis
// axis[a], sign[a] its direction; det = +1.
struct Rotation {
  std::array<int, 3> axis;
  std::array<int, 3> sign;
};

// The 24 rotations, the identity first.
inline std::vector<Rotation> cube_rotations() {
  std::vector<Rotation> all;
  const std::array<std::array<int, 3>, 6> perms = {
      {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}}};
  for (int p = 0; p < 6; ++p) {
    const int parity = p < 3 ? 1 : -1;
    for (int s = 0; s < 8; ++s) {
      const std::array<int, 3> sign = {s & 1 ? -1 : 1, s & 2 ? -1 : 1, s & 4 ? -1 : 1};
      if (sign[0] * sign[1] * sign[2] * parity == 1) all.push_back({perms[p], sign});
    }
  }
  return all;
}

// The brick [0, 2] x [0, 1] x [0, 1], 2n x n x n trees, as two blocks of n^3
// trees: A on [0, 1]^3 in space's axes, B on [1, 2] x [0, 1]^2 turned by r
// about its center, so the blocks meet at x = 1 by whichever side of B r
// turns there, in its orientation. Corners named by their point of the
// box's 3 x 2 x 2 lattice (x + 3 (y + 2 z)); every side not glued tagged
// with the brick's side it is on. Both positions exact on dyadic lattice
// points (their arithmetic is), so a node is where the brick's is, to the
// bit.
inline std::vector<forest::Block> rotated_pair(const Rotation& r, int n) {
  const auto name = [](int x, int y, int z) { return std::int64_t{x + 3 * (y + 2 * z)}; };
  forest::Block a;
  a.trees = {n, n, n};
  for (int k = 0; k < 8; ++k) a.corners[k] = name(k & 1, (k >> 1) & 1, k >> 2);
  a.position = [n](const mesh::Vec3& u) { return mesh::Vec3{u[0] / n, u[1] / n, u[2] / n}; };
  forest::Block b;
  b.trees = {n, n, n};
  const mesh::Vec3 center = {1.5, 0.5, 0.5};
  const auto turn = [r, center](const mesh::Vec3& v) {
    mesh::Vec3 x = center;
    for (int d = 0; d < 3; ++d) x[r.axis[d]] += r.sign[d] * v[d];
    return x;
  };
  for (int k = 0; k < 8; ++k) {
    const mesh::Vec3 x = turn({(k & 1) - 0.5, ((k >> 1) & 1) - 0.5, (k >> 2) - 0.5});
    b.corners[k] = name(static_cast<int>(x[0]), static_cast<int>(x[1]), static_cast<int>(x[2]));
  }
  b.position = [n, turn](const mesh::Vec3& u) {
    return turn({u[0] / n - 0.5, u[1] / n - 0.5, u[2] / n - 0.5});
  };
  for (int s = 0; s < 6; ++s) {
    const int out = r.sign[s / 2] * (s % 2 == 0 ? -1 : 1);
    b.side_tag[s] = 2 * r.axis[s / 2] + (out > 0 ? 1 : 0);
  }
  return {a, b};
}

// The quarter disc r <= radius, z in [0, height], of three blocks: C, the
// square [0, a]^2 of n x n x 1 trees; X, m x n x 1 trees on C's +x side out
// to the arc's first 45 degrees; Y, as X, on C's +y side out to the rest.
// X's and Y's lattice x runs out from the square to the arc (each lattice
// line straight), y counterclockwise, z along z. The three meet along the
// edge x = y = a, 3 trees around it; C's +y side is Y's -x side backwards.
// Tags: the planes x = 0 and y = 0 sides 0 and 2, the arc side 1, z sides
// 4 and 5 (side 3 unused).
inline std::vector<forest::Block> quarter_disc(int n, int m, double a = 0.5,
                                               double radius = 1.0, double height = 0.1) {
  constexpr double kQuarterPi = 0.78539816339744830962;
  // Corners: O (0, 0), A (a, 0), B (a, a), D (0, a), and on the arc E (at
  // 0 degrees), F (45), G (90); + 7 at z = height.
  enum : std::int64_t { O, A, B, D, E, F, G };
  const auto names = [](std::array<std::int64_t, 4> bottom) {
    std::array<std::int64_t, 8> c{};
    for (int k = 0; k < 4; ++k) {
      c[k] = bottom[k];
      c[k + 4] = bottom[k] + 7;
    }
    return c;
  };
  forest::Block c;
  c.trees = {n, n, 1};
  c.corners = names({O, A, D, B});
  c.position = [n, a, height](const mesh::Vec3& u) {
    return mesh::Vec3{a * u[0] / n, a * u[1] / n, height * u[2]};
  };
  c.side_tag = {0, 1, 2, 3, 4, 5};  // +x and +y glued
  // A sector from its inner side's points (on the square) and its arc's.
  const auto sector = [n, m, radius, height](auto inner, double first_angle) {
    return [=](const mesh::Vec3& u) {
      const double s = u[0] / m, t = u[1] / n;
      const mesh::Vec3 in = inner(t);
      const double angle = first_angle + kQuarterPi * t;
      return mesh::Vec3{in[0] + s * (radius * std::cos(angle) - in[0]),
                        in[1] + s * (radius * std::sin(angle) - in[1]), height * u[2]};
    };
  };
  forest::Block x;
  x.trees = {m, n, 1};
  x.corners = names({A, E, B, F});
  x.position = sector([a](double t) { return mesh::Vec3{a, a * t, 0.0}; }, 0.0);
  x.side_tag = {0, 1, 2, 3, 4, 5};  // -x and +y glued
  forest::Block y;
  y.trees = {m, n, 1};
  y.corners = names({B, F, D, G});
  y.position = sector([a](double t) { return mesh::Vec3{a * (1.0 - t), a, 0.0}; }, kQuarterPi);
  y.side_tag = {0, 1, 2, 0, 4, 5};  // -x and -y glued, +y on x = 0
  return {c, x, y};
}

}  // namespace hydro::test
