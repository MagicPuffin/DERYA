// Checks of the invariants every mesh::Mesh must satisfy, whatever produced
// it (the structured generator, the forest). Shared by the mesh and forest
// tests.
#pragma once

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "mesh.hpp"

namespace hydro::test {

using mesh::Index;
using mesh::IndexRange;
using mesh::Mesh;

using Nodes = std::vector<Index>;

inline Nodes nodes_of(IndexRange r) { return Nodes(r.begin(), r.end()); }

// True if b is a cyclic rotation of a.
inline bool same_cycle(const Nodes& a, const Nodes& b) {
  if (a.size() != b.size()) return false;
  const std::size_t size = a.size();
  for (std::size_t s = 0; s < size; ++s) {
    bool match = true;
    for (std::size_t n = 0; n < size; ++n) {
      if (a[(n + s) % size] != b[n]) match = false;
    }
    if (match) return true;
  }
  return false;
}

inline std::array<double, 3> node(const Mesh& m, Index n) {
  return {m.node_x[n], m.node_y[n], m.node_z[n]};
}

// Structural invariants that must hold for any mesh, independent of numbering:
//   - the CSR offsets start at 0, never decrease, and end at their arrays'
//     sizes; every cell face's face corners are corners of that cell; a
//     cell's faces come side by side (cell_face_side), all six sides;
//   - each cell face j, read through its face corners, is face cell_faces[j]
//     with the same orientation if the cell owns it and the reversed
//     orientation if it is the neighbor;
//   - geometrically, each face's right-hand normal points out of its owner
//     (skipped for a zero-area face, the x_min faces on a polar axis); a
//     face has at least 4 nodes (more with hanging nodes).
inline void check_offsets(const std::vector<Index>& offset, std::size_t entries) {
  REQUIRE(!offset.empty());
  CHECK(offset.front() == 0);
  CHECK(std::is_sorted(offset.begin(), offset.end()));
  CHECK(static_cast<std::size_t>(offset.back()) == entries);
}

inline void check_face_consistency(const Mesh& m) {
  check_offsets(m.cell_node_offset, m.cell_nodes.size());
  check_offsets(m.cell_face_offset, m.cell_faces.size());
  check_offsets(m.cell_face_corner_offset, m.cell_face_corners.size());
  check_offsets(m.face_node_offset, m.face_nodes.size());
  CHECK(m.cell_face_corner_offset.size() == m.cell_faces.size() + 1);
  // Each cell's faces side by side, -x to +z, every side present.
  REQUIRE(m.cell_face_side.size() == m.cell_faces.size());
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    int next = 0;
    for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
      const int side = m.cell_face_side[j];
      CHECK((side == next || side == next - 1));
      if (side == next) ++next;
    }
    CHECK(next == mesh::kNumSides);
  }
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
      INFO("cell " << c << ", cell face " << j);
      const Index f = m.cell_faces[j];
      Nodes local;
      for (const Index e : m.cell_face_corners_of(j)) {
        const Index g = m.cell_face_corners[e];
        CHECK(g >= m.cell_node_offset[c]);
        CHECK(g < m.cell_node_offset[c + 1]);
        local.push_back(m.cell_nodes[g]);
      }
      const Nodes face = nodes_of(m.face_nodes_of(f));
      if (m.face_owner[f] == c) {
        CHECK(same_cycle(local, face));
      } else {
        CHECK(m.face_neighbor[f] == c);
        CHECK(same_cycle(Nodes(local.rbegin(), local.rend()), face));
      }
    }
  }

  for (Index f = 0; f < m.num_faces(); ++f) {
    INFO("face " << f);
    const IndexRange fn = m.face_nodes_of(f);
    REQUIRE(fn.size() >= 4);
    std::array<double, 3> normal;
    if (fn.size() == 4) {
      // Normal from the diagonals: (p2 - p0) x (p3 - p1).
      const auto p0 = node(m, fn[0]), p1 = node(m, fn[1]);
      const auto p2 = node(m, fn[2]), p3 = node(m, fn[3]);
      const std::array<double, 3> d1 = {p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
      const std::array<double, 3> d2 = {p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]};
      normal = {d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2],
                d1[0] * d2[1] - d1[1] * d2[0]};
    } else {
      // A polygon with hanging nodes: its area vector (Eq. 5's sum).
      normal = {};
      for (const auto& v : mesh::face_area_vectors(m, f)) {
        for (int d = 0; d < 3; ++d) normal[d] += v[d];
      }
    }
    std::array<double, 3> face_c{}, cell_c{};
    for (const Index n : fn) {
      const auto p = node(m, n);
      for (int d = 0; d < 3; ++d) face_c[d] += p[d] / fn.size();
    }
    const IndexRange owner_nodes = m.cell_nodes_of(m.face_owner[f]);
    for (const Index n : owner_nodes) {
      const auto p = node(m, n);
      for (int d = 0; d < 3; ++d) cell_c[d] += p[d] / owner_nodes.size();
    }
    if (normal == std::array<double, 3>{0.0, 0.0, 0.0}) continue;
    double outward = 0.0;
    for (int d = 0; d < 3; ++d) outward += normal[d] * (face_c[d] - cell_c[d]);
    CHECK(outward > 0.0);
  }
}

// Total area vector of face f (out of its owner).
inline std::array<double, 3> face_vector(const Mesh& m, Index f) {
  std::array<double, 3> total{};
  for (const auto& v : mesh::face_area_vectors(m, f)) {
    for (int d = 0; d < 3; ++d) total[d] += v[d];
  }
  return total;
}

// GCL: each cell's outward face vectors sum to zero, relative to its largest.
inline void check_closed_cells(const Mesh& m) {
  for (Index c = 0; c < m.num_cells(); ++c) {
    std::array<double, 3> sum{};
    double scale = 0.0;
    for (const Index f : m.cell_faces_of(c)) {
      const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
      const auto v = face_vector(m, f);
      for (int d = 0; d < 3; ++d) {
        sum[d] += sign * v[d];
        scale = std::max(scale, std::abs(v[d]));
      }
    }
    INFO("cell " << c);
    for (int d = 0; d < 3; ++d) CHECK_THAT(sum[d], Catch::Matchers::WithinAbs(0.0, 1e-15 * scale));
  }
}

}  // namespace hydro::test
