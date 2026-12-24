#include "mesh.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace hydro::mesh {

namespace {

enum LocalFace { kXMinus = 0, kXPlus, kYMinus, kYPlus, kZMinus, kZPlus };

// The generator's hex: local face l's corners (positions among the cell's 8
// nodes), faces ordered -x, +x, -y, +y, -z, +z, each face's corners by the
// right-hand rule with the normal out of the cell (mesh.hpp).
constexpr int kHexCorners = 8;
constexpr int kHexFaces = 6;
constexpr int kQuadNodes = 4;
constexpr std::array<std::array<int, kQuadNodes>, kHexFaces> kHexFaceCorners = {{
    {0, 4, 7, 3},  // -x
    {1, 2, 6, 5},  // +x
    {0, 1, 5, 4},  // -y
    {3, 7, 6, 2},  // +y
    {0, 3, 2, 1},  // -z
    {4, 5, 6, 7},  // +z
}};

// (cos, sin) of theta degrees, exact at multiples of 90 and with cos and sin
// swapped between theta and 90 - theta within a quadrant: theta = 90 q + phi
// with phi in [0, 90), the angle evaluated is phi or 90 - phi (exact
// differences), whichever is at most 45.
std::array<double, 2> cos_sin_degrees(double theta) {
  constexpr double kRadian = 3.14159265358979323846 / 180.0;
  double q = std::floor(theta / 90.0);
  double phi = theta - 90.0 * q;
  if (phi >= 90.0) {  // round-off just below a multiple of 90
    phi = 0.0;
    q += 1.0;
  }
  double c, s;
  if (phi <= 45.0) {
    c = std::cos(phi * kRadian);
    s = std::sin(phi * kRadian);
  } else {
    c = std::sin((90.0 - phi) * kRadian);
    s = std::cos((90.0 - phi) * kRadian);
  }
  // Rotate by q quarter turns.
  switch (((static_cast<long>(q) % 4) + 4) % 4) {
    case 1: return {-s, c};
    case 2: return {-c, -s};
    case 3: return {s, -c};
    default: return {c, s};
  }
}

}  // namespace

void check_structured_spec(const StructuredMeshSpec& spec) {
  if (spec.nx < 1 || spec.ny < 1 || spec.nz < 1) {
    throw std::invalid_argument("structured mesh: nx, ny and nz must be >= 1");
  }
  if (!spec.x_nodes.empty() && spec.x_nodes.size() != static_cast<std::size_t>(spec.nx) + 1) {
    throw std::invalid_argument("structured mesh: x_nodes needs nx + 1 values");
  }
  if (spec.mapping != MeshMapping::Polar) return;
  if (!(spec.x_min >= 0.0)) {
    throw std::invalid_argument("structured mesh: polar needs r = x_min >= 0");
  }
  const double span = spec.y_max - spec.y_min;
  if (!(span > 0.0 && span <= 180.0)) {
    throw std::invalid_argument("structured mesh: polar needs 0 < y_max - y_min <= 180 degrees");
  }
  if (!(span / spec.ny < 180.0)) {
    throw std::invalid_argument("structured mesh: polar cells must span less than 180 degrees");
  }
}

Vec3 structured_position(const StructuredMeshSpec& spec, double i, double j, double k) {
  const double dx = (spec.x_max - spec.x_min) / spec.nx;
  const double dy = (spec.y_max - spec.y_min) / spec.ny;
  const double dz = (spec.z_max - spec.z_min) / spec.nz;
  double x = spec.x_min + i * dx;
  if (!spec.x_nodes.empty()) {
    const auto i0 = static_cast<std::size_t>(std::floor(i));
    const double t = i - static_cast<double>(i0);
    x = t == 0.0 ? spec.x_nodes[i0]
                 : spec.x_nodes[i0] + t * (spec.x_nodes[i0 + 1] - spec.x_nodes[i0]);
  }
  const double y = spec.y_min + j * dy;
  const double z = spec.z_min + k * dz;
  if (spec.mapping == MeshMapping::Polar) {
    // The last plane exactly as given (y_min + ny dy need not be).
    const double theta = j == spec.ny ? spec.y_max : y;
    const auto [c, s] = cos_sin_degrees(theta);
    return {x * c, x * s, z};
  }
  return {x, y, z};
}

Vec3 structured_node_position(const StructuredMeshSpec& spec, Index i, Index j, Index k) {
  return structured_position(spec, i, j, k);
}

Mesh generate_structured_mesh(const StructuredMeshSpec& spec) {
  check_structured_spec(spec);
  const Index nx = spec.nx, ny = spec.ny, nz = spec.nz;
  // Polar with r_min = 0: one node per k on the axis.
  const bool axis = spec.mapping == MeshMapping::Polar && spec.x_min == 0.0;

  // node_ids[(k (ny+1) + j) (nx+1) + i]: the id of structured node (i, j, k).
  std::vector<Index> node_ids((nx + 1) * (ny + 1) * (nz + 1));
  auto node_id = [&](Index i, Index j, Index k) {
    return node_ids[k * (ny + 1) * (nx + 1) + j * (nx + 1) + i];
  };
  auto cell_id = [&](Index i, Index j, Index k) {
    return k * ny * nx + j * nx + i;
  };
  const Index fx_count = (nx + 1) * ny * nz;
  const Index fy_count = nx * (ny + 1) * nz;
  auto x_face_id = [&](Index i, Index j, Index k) {
    return k * ny * (nx + 1) + j * (nx + 1) + i;
  };
  auto y_face_id = [&](Index i, Index j, Index k) {
    return fx_count + k * (ny + 1) * nx + j * nx + i;
  };
  auto z_face_id = [&](Index i, Index j, Index k) {
    return fx_count + fy_count + k * ny * nx + j * nx + i;
  };

  Mesh m;

  const Index num_nodes = (nx + 1) * (ny + 1) * (nz + 1);
  m.node_x.reserve(num_nodes);
  m.node_y.reserve(num_nodes);
  m.node_z.reserve(num_nodes);
  for (Index k = 0; k <= nz; ++k) {
    for (Index j = 0; j <= ny; ++j) {
      for (Index i = 0; i <= nx; ++i) {
        Index& id = node_ids[k * (ny + 1) * (nx + 1) + j * (nx + 1) + i];
        if (axis && i == 0 && j > 0) {
          id = node_id(0, 0, k);
          continue;
        }
        id = static_cast<Index>(m.node_x.size());
        const Vec3 x = structured_node_position(spec, i, j, k);
        m.node_x.push_back(x[0]);
        m.node_y.push_back(x[1]);
        m.node_z.push_back(x[2]);
      }
    }
  }

  const Index num_cells = nx * ny * nz;
  // The flat face-corner indices, 24 per cell, must fit in Index.
  if (num_cells > std::numeric_limits<Index>::max() / (kHexFaces * kQuadNodes)) {
    throw std::invalid_argument("generate_structured_mesh: too many cells for Index");
  }
  m.cell_node_offset.reserve(num_cells + 1);
  m.cell_nodes.reserve(static_cast<std::size_t>(num_cells) * kHexCorners);
  m.cell_face_offset.reserve(num_cells + 1);
  m.cell_faces.reserve(static_cast<std::size_t>(num_cells) * kHexFaces);
  m.cell_face_corner_offset.reserve(static_cast<std::size_t>(num_cells) * kHexFaces + 1);
  m.cell_face_corners.reserve(static_cast<std::size_t>(num_cells) * kHexFaces * kQuadNodes);
  m.cell_face_side.reserve(static_cast<std::size_t>(num_cells) * kHexFaces);
  for (Index k = 0; k < nz; ++k) {
    for (Index j = 0; j < ny; ++j) {
      for (Index i = 0; i < nx; ++i) {
        const Index first_corner = static_cast<Index>(m.cell_nodes.size());
        for (const Index p : {node_id(i, j, k), node_id(i + 1, j, k),
                              node_id(i + 1, j + 1, k), node_id(i, j + 1, k),
                              node_id(i, j, k + 1), node_id(i + 1, j, k + 1),
                              node_id(i + 1, j + 1, k + 1), node_id(i, j + 1, k + 1)}) {
          m.cell_nodes.push_back(p);
        }
        m.cell_node_offset.push_back(static_cast<Index>(m.cell_nodes.size()));
        for (const Index f : {x_face_id(i, j, k), x_face_id(i + 1, j, k),
                              y_face_id(i, j, k), y_face_id(i, j + 1, k),
                              z_face_id(i, j, k), z_face_id(i, j, k + 1)}) {
          m.cell_faces.push_back(f);
        }
        m.cell_face_offset.push_back(static_cast<Index>(m.cell_faces.size()));
        for (int l = 0; l < kHexFaces; ++l) {
          for (const int corner : kHexFaceCorners[l]) {
            m.cell_face_corners.push_back(first_corner + corner);
          }
          m.cell_face_corner_offset.push_back(static_cast<Index>(m.cell_face_corners.size()));
          m.cell_face_side.push_back(l);
        }
      }
    }
  }

  const Index num_faces = fx_count + fy_count + nx * ny * (nz + 1);
  m.face_node_offset.reserve(num_faces + 1);
  m.face_nodes.reserve(static_cast<std::size_t>(num_faces) * kQuadNodes);
  m.face_owner.reserve(num_faces);
  m.face_neighbor.reserve(num_faces);
  m.face_boundary.reserve(num_faces);

  // A face on the low side of the domain is owned by the cell above it (seen
  // through that cell's minus face); every other face is owned by the cell
  // below it (seen through its plus face), with the cell above as neighbor
  // unless the face is on the high boundary. A boundary face's side is the
  // owner's local face it was seen through.
  auto add_face = [&](Index owner, int local_face, Index neighbor) {
    for (const int corner : kHexFaceCorners[local_face]) {
      m.face_nodes.push_back(m.cell_nodes[m.cell_node_offset[owner] + corner]);
    }
    m.face_node_offset.push_back(static_cast<Index>(m.face_nodes.size()));
    m.face_owner.push_back(owner);
    m.face_neighbor.push_back(neighbor);
    m.face_boundary.push_back(neighbor == kNoCell ? local_face : kInteriorFace);
  };
  for (Index k = 0; k < nz; ++k) {
    for (Index j = 0; j < ny; ++j) {
      for (Index i = 0; i <= nx; ++i) {
        if (i == 0) {
          add_face(cell_id(0, j, k), kXMinus, kNoCell);
        } else {
          add_face(cell_id(i - 1, j, k), kXPlus,
                   i < nx ? cell_id(i, j, k) : kNoCell);
        }
      }
    }
  }
  for (Index k = 0; k < nz; ++k) {
    for (Index j = 0; j <= ny; ++j) {
      for (Index i = 0; i < nx; ++i) {
        if (j == 0) {
          add_face(cell_id(i, 0, k), kYMinus, kNoCell);
        } else {
          add_face(cell_id(i, j - 1, k), kYPlus,
                   j < ny ? cell_id(i, j, k) : kNoCell);
        }
      }
    }
  }
  for (Index k = 0; k <= nz; ++k) {
    for (Index j = 0; j < ny; ++j) {
      for (Index i = 0; i < nx; ++i) {
        if (k == 0) {
          add_face(cell_id(i, j, 0), kZMinus, kNoCell);
        } else {
          add_face(cell_id(i, j, k - 1), kZPlus,
                   k < nz ? cell_id(i, j, k) : kNoCell);
        }
      }
    }
  }

  return m;
}

void face_area_vectors(const Mesh& m, Index f, Vec3* out) {
  const IndexRange fn = m.face_nodes_of(f);
  const Index count = fn.size();
  const auto position = [&](Index n) -> Vec3 {
    return {m.node_x[fn[n]], m.node_y[fn[n]], m.node_z[fn[n]]};
  };

  Vec3 center = {0.0, 0.0, 0.0};
  for (Index n = 0; n < count; ++n) {
    const Vec3 x = position(n);
    for (int d = 0; d < 3; ++d) center[d] += x[d] / count;
  }

  // out[n] first holds the area vector of triangle (p*_f, x[n], x[n+1]).
  Vec3 total = {0.0, 0.0, 0.0};
  for (Index n = 0; n < count; ++n) {
    const Vec3 b = position(n);
    const Vec3 c = position((n + 1) % count);
    const Vec3 u = {b[0] - center[0], b[1] - center[1], b[2] - center[2]};
    const Vec3 v = {c[0] - center[0], c[1] - center[1], c[2] - center[2]};
    out[n] = {0.5 * (u[1] * v[2] - u[2] * v[1]),
              0.5 * (u[2] * v[0] - u[0] * v[2]),
              0.5 * (u[0] * v[1] - u[1] * v[0])};
    for (int d = 0; d < 3; ++d) total[d] += out[n][d];
  }

  // Node n touches triangles n-1 and n; downwards, so out[n-1] still holds
  // its triangle when node n reads it.
  const Vec3 last = out[count - 1];
  for (Index n = count - 1; n >= 0; --n) {
    const Vec3 before = n > 0 ? out[n - 1] : last;
    for (int d = 0; d < 3; ++d) {
      out[n][d] = (before[d] + out[n][d] + total[d] / count) / 3.0;
    }
  }
}

std::vector<Vec3> face_area_vectors(const Mesh& m, Index f) {
  std::vector<Vec3> result(m.face_nodes_of(f).size());
  face_area_vectors(m, f, result.data());
  return result;
}

NodeCorners node_corners(const Mesh& m) {
  for (Index c = 0; c < m.num_cells(); ++c) {
    if (m.corners(c).size() > kMaxCellNodes) {
      throw std::invalid_argument("node_corners: cell " + std::to_string(c) + " has more than " +
                                  std::to_string(kMaxCellNodes) + " nodes");
    }
  }
  NodeCorners nc;
  // Counts, offsets, then the entries in the order of the scatter loops.
  nc.face_offset.assign(m.num_nodes() + 1, 0);
  nc.corner_offset.assign(m.num_nodes() + 1, 0);
  for (const Index g : m.cell_face_corners) ++nc.face_offset[m.cell_nodes[g] + 1];
  for (const Index p : m.cell_nodes) ++nc.corner_offset[p + 1];
  for (Index p = 0; p < m.num_nodes(); ++p) {
    nc.face_offset[p + 1] += nc.face_offset[p];
    nc.corner_offset[p + 1] += nc.corner_offset[p];
  }
  nc.face_corners.resize(nc.face_offset.back());
  nc.face_corner_cells.resize(nc.face_offset.back());
  nc.corners.resize(nc.corner_offset.back());
  std::vector<Index> next_face(nc.face_offset.begin(), nc.face_offset.end() - 1);
  std::vector<Index> next_corner(nc.corner_offset.begin(), nc.corner_offset.end() - 1);
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (const Index e : m.face_corners(c)) {
      const Index p = m.cell_nodes[m.cell_face_corners[e]];
      nc.face_corners[next_face[p]] = e;
      nc.face_corner_cells[next_face[p]++] = c;
    }
  }
  for (Index g = 0; g < m.num_corners(); ++g) {
    nc.corners[next_corner[m.cell_nodes[g]]++] = g;
  }
  nc.order.reserve(m.num_nodes());
  std::vector<bool> reached(m.num_nodes(), false);
  for (const Index p : m.cell_nodes) {
    if (reached[p]) continue;
    reached[p] = true;
    if (m.internal_node(p)) nc.order.push_back(p);
  }
  // A node in no cell has no corners; it still gets its (empty) gather.
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (!reached[p] && m.internal_node(p)) nc.order.push_back(p);
  }
  return nc;
}

void apply_saltzman_skew(Mesh& m, const StructuredMeshSpec& spec) {
  const double pi = std::acos(-1.0);
  const double length = spec.x_max - spec.x_min;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p];
    m.node_x[p] = x + (spec.y_max - y) * std::sin(pi * (x - spec.x_min) / length);
  }
}

}  // namespace hydro::mesh
