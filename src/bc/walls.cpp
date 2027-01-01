#include "walls.hpp"

#include <algorithm>
#include <cmath>

#include "sync.hpp"

namespace hydro::bc {

using mesh::Index;

namespace {

double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Vec3 node(const mesh::Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }

}  // namespace

bool is_wall(const mesh::Mesh& m, const BoundarySet& bcs, Index f, WallTypes types) {
  const int side = m.face_boundary[f];
  if (side == mesh::kInteriorFace) return false;
  const BoundaryType t = bcs[side].type;
  return t == BoundaryType::Symmetry ||
         (t == BoundaryType::Piston && types == WallTypes::SymmetryAndPiston);
}

Walls find_walls(const mesh::Mesh& m, const BoundarySet& bcs, WallTypes types) {
  Walls w;
  w.node_mask.assign(m.num_nodes(), 0u);
  // Each side's plane is summed over every wall face of the mesh, in face
  // order: the steps (a point, or an area term) of this rank's faces (those
  // of its cells, in local order), then every rank's in rank order, which is
  // the global face order, replayed alike on every rank.
  struct Step {
    int side;
    int point;  // 1: w.point[side] = x; 0: area[side] += x
    Vec3 x;
  };
  std::vector<Step> steps;
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (!is_wall(m, bcs, f, types)) continue;
    const int side = m.face_boundary[f];
    const mesh::IndexRange fn = m.face_nodes_of(f);
    for (const Index p : fn) w.node_mask[p] |= 1u << side;
    if (!m.owns_cell(m.face_owner[f])) continue;
    steps.push_back({side, 1, node(m, fn[0])});
    // The face's area vector, as twice the sum over its fan from node 0.
    for (Index k = 1; k + 1 < fn.size(); ++k) {
      steps.push_back({side, 0, cross(sub(node(m, fn[k]), node(m, fn[0])),
                                      sub(node(m, fn[k + 1]), node(m, fn[0])))});
    }
  }
  std::array<Vec3, mesh::kNumSides> area{};
  for (const Step& step : mesh::all_gather(m, steps)) {
    if (step.point) {
      w.point[step.side] = step.x;
    } else {
      for (int d = 0; d < 3; ++d) area[step.side][d] += step.x[d];
    }
  }
  for (int side = 0; side < mesh::kNumSides; ++side) {
    const double norm = std::sqrt(dot(area[side], area[side]));
    if (norm > 0.0) {
      for (int d = 0; d < 3; ++d) w.normal[side][d] = area[side][d] / norm;
    }
  }
  return w;
}

Vec3 reflect_point(Vec3 x, unsigned mask, const Walls& w) {
  for (int side = 0; side < mesh::kNumSides; ++side) {
    if (!(mask & (1u << side))) continue;
    const double h = 2.0 * dot(sub(x, w.point[side]), w.normal[side]);
    for (int d = 0; d < 3; ++d) x[d] -= h * w.normal[side][d];
  }
  return x;
}

Vec3 reflect_vector(Vec3 v, unsigned mask, const Walls& w) {
  for (int side = 0; side < mesh::kNumSides; ++side) {
    if (!(mask & (1u << side))) continue;
    const double h = 2.0 * dot(v, w.normal[side]);
    for (int d = 0; d < 3; ++d) v[d] -= h * w.normal[side][d];
  }
  return v;
}

unsigned cell_wall_mask(const mesh::Mesh& m, const Walls& w, Index c) {
  unsigned mask = 0;
  for (const Index p : m.cell_nodes_of(c)) mask |= w.node_mask[p];
  return mask;
}

std::uint64_t image_sets(const mesh::Mesh& m, const Walls& w, Index c, Index n) {
  std::uint64_t sets = 0;
  const mesh::IndexRange other = m.cell_nodes_of(n);
  for (const Index p : m.cell_nodes_of(c)) {
    const unsigned mp = w.node_mask[p];
    if (!mp || std::find(other.begin(), other.end(), p) == other.end()) continue;
    for (unsigned S = mp; S; S = (S - 1) & mp) sets |= std::uint64_t{1} << S;
  }
  return sets;
}

}  // namespace hydro::bc
