#include "amr.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "limiter.hpp"
#include "sync.hpp"

namespace hydro::amr {

namespace {

using forest::Fate;
using forest::LatticePoint;

// Round-off by which the second-order refinement's bounds are widened,
// relative to the bound times the child's volume (as the remap's FCR).
constexpr double kBoundRoundoff = 1e-12;

// The most node neighborhoods around a non-star cell within which a regrid
// drops its flags before giving up (regrid).
constexpr int kMaxHoldRings = 8;

struct LatticeHash {
  std::size_t operator()(const LatticePoint& p) const {
    std::uint64_t h = static_cast<std::uint64_t>(p[0]) * 0x9E3779B97F4A7C15ULL;
    h ^= static_cast<std::uint64_t>(p[1]) * 0xC2B2AE3D27D4EB4FULL + (h << 6) + (h >> 2);
    h ^= static_cast<std::uint64_t>(p[2]) * 0x165667B19E3779F9ULL + (h << 6) + (h >> 2);
    return static_cast<std::size_t>(h);
  }
};

double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double volume6(const Vec3& o, const Vec3& a, const Vec3& b, const Vec3& c) {
  return dot(sub(a, o), cross(sub(b, o), sub(c, o)));
}

Vec3 node(const remap::Positions& x, Index p) { return {x.x[p], x.y[p], x.z[p]}; }
void set_node(remap::Positions& x, Index p, const Vec3& v) {
  x.x[p] = v[0];
  x.y[p] = v[1];
  x.z[p] = v[2];
}

// A point of an octant's 3 x 3 x 3 lattice, (a, b, c) in {0, 1, 2}^3 halves
// of its edge from its origin.
using LatticeOffset = std::array<int, 3>;

LatticePoint lattice_point(const LatticePoint& origin, std::int64_t half, const LatticeOffset& o) {
  return {origin[0] + o[0] * half, origin[1] + o[1] * half, origin[2] + o[2] * half};
}

bool is_corner(const LatticeOffset& o) { return o[0] != 1 && o[1] != 1 && o[2] != 1; }

// Whether an octant's corner k (p4est order) is around point o of its
// lattice: o is in the closure of the child at corner k.
bool around(int k, const LatticeOffset& o) {
  for (int d = 0; d < 3; ++d) {
    const int bit = (k >> d) & 1;
    if ((o[d] == 0 && bit) || (o[d] == 2 && !bit)) return false;
  }
  return true;
}

// An octant by its first corner and level.
struct Place {
  LatticePoint origin;
  int level;
  bool operator==(const Place& o) const { return origin == o.origin && level == o.level; }
};
struct PlaceHash {
  std::size_t operator()(const Place& p) const {
    return LatticeHash{}(p.origin) ^ (static_cast<std::size_t>(p.level) * 0x9E3779B97F4A7C15ULL);
  }
};

// The mean of an octant's corners (p4est order, corner k at offset 2 (k & 1,
// (k >> 1) & 1, k >> 2)) around point o of its lattice: an edge midpoint's 2,
// a face center's 4, the center's 8, summed in corner order. Every place a
// point's position comes from its octant's corners uses this, so a point
// placed twice, from one octant or from another sharing its edge or face,
// lands on the same bits.
Vec3 corner_mean(const std::array<Vec3, 8>& corner, const LatticeOffset& o) {
  Vec3 sum = {0.0, 0.0, 0.0};
  int count = 0;
  for (int k = 0; k < 8; ++k) {
    if (!around(k, o)) continue;
    for (int d = 0; d < 3; ++d) sum[d] += corner[k][d];
    ++count;
  }
  const double scale = 1.0 / count;  // a power of 2: exact
  return {sum[0] * scale, sum[1] * scale, sum[2] * scale};
}

// The external nodes' positions (mesh::Partition) from their owners.
void sync_positions(const mesh::Mesh& m, remap::Positions& x) {
  if (!m.partition) return;
  std::vector<Vec3> v(x.x.size());
  for (std::size_t p = 0; p < v.size(); ++p) v[p] = {x.x[p], x.y[p], x.z[p]};
  mesh::sync_external_nodes(m, v);
  for (std::size_t p = 0; p < v.size(); ++p) {
    x.x[p] = v[p][0];
    x.y[p] = v[p][1];
    x.z[p] = v[p][2];
  }
}

std::array<Vec3, 8> octant_corners(const mesh::Mesh& m, const remap::Positions& x, Index c) {
  std::array<Vec3, 8> corner;
  const mesh::IndexRange nodes = m.cell_nodes_of(c);
  for (int k = 0; k < 8; ++k) corner[k] = node(x, nodes[k]);
  return corner;
}

std::array<Vec3, 8> corner_velocities(const mesh::Mesh& m, const std::vector<Vec3>& v, Index c) {
  std::array<Vec3, 8> corner;
  const mesh::IndexRange nodes = m.cell_nodes_of(c);
  for (int k = 0; k < 8; ++k) corner[k] = v[nodes[k]];
  return corner;
}

// The 6 octant sides' center and edge midpoints, as lattice offsets: side l
// (-x, +x, -y, +y, -z, +z) has axis l / 2 at 2 (l & 1).
struct SidePoints {
  LatticeOffset center;
  std::array<LatticeOffset, 4> edge;
};
SidePoints side_points(int l) {
  const int axis = l / 2, u = (axis + 1) % 3, v = (axis + 2) % 3;
  SidePoints s;
  s.center[axis] = 2 * (l & 1);
  s.center[u] = 1;
  s.center[v] = 1;
  const std::array<std::array<int, 2>, 4> uv = {{{1, 0}, {1, 2}, {0, 1}, {2, 1}}};
  for (int e = 0; e < 4; ++e) {
    s.edge[e][axis] = s.center[axis];
    s.edge[e][u] = uv[e][0];
    s.edge[e][v] = uv[e][1];
  }
  return s;
}

}  // namespace

bool cell_is_valid(const mesh::Mesh& m, const remap::Positions& x, Index c) {
  // Face centers, as remap::cell_geometry (the mean of each face's nodes).
  const auto face_center = [&](Index f) {
    const mesh::IndexRange fn = m.face_nodes_of(f);
    const double count = fn.size();
    Vec3 center = {0.0, 0.0, 0.0};
    for (const Index p : fn) {
      const Vec3 xp = node(x, p);
      for (int d = 0; d < 3; ++d) center[d] += xp[d] / count;
    }
    return center;
  };
  const mesh::IndexRange nodes = m.cell_nodes_of(c);
  Vec3 o = {0.0, 0.0, 0.0};
  for (const Index p : nodes) {
    const Vec3 xp = node(x, p);
    for (int d = 0; d < 3; ++d) o[d] += xp[d] / nodes.size();
  }
  // Each face triangle (a, b, p*_f), outward from c.
  const auto for_each_triangle = [&](auto&& visit) {
    for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
      const Vec3 center = face_center(m.cell_faces[j]);
      const mesh::Interval corners = m.cell_face_corners_of(j);
      for (Index e = corners.first; e < corners.last; ++e) {
        const Index next = e + 1 < corners.last ? e + 1 : corners.first;
        visit(node(x, m.cell_nodes[m.cell_face_corners[e]]),
              node(x, m.cell_nodes[m.cell_face_corners[next]]), center);
      }
    }
  };
  double v6 = 0.0;
  Vec3 moment = {0.0, 0.0, 0.0};
  for_each_triangle([&](const Vec3& a, const Vec3& b, const Vec3& center) {
    const double t6 = volume6(o, a, b, center);
    v6 += t6;
    for (int d = 0; d < 3; ++d) moment[d] += t6 * (a[d] + b[d] + center[d] - 3.0 * o[d]);
  });
  if (!(v6 > 0.0)) return false;
  Vec3 centroid;
  for (int d = 0; d < 3; ++d) centroid[d] = o[d] + moment[d] / (4.0 * v6);
  bool valid = true;
  for_each_triangle([&](const Vec3& a, const Vec3& b, const Vec3& center) {
    if (!(volume6(centroid, a, b, center) > 0.0)) valid = false;
  });
  return valid;
}

RegridStats regrid(forest::Forest& forest, forest::ForestMesh& fm, lagrangian::HydroState& s,
                   std::vector<Vec3>& node_velocity, std::vector<int> flag,
                   const bc::BoundarySet& bcs, int order) {
  if (order != 1 && order != 2) {
    throw std::invalid_argument("regrid: order must be 1 or 2, not " + std::to_string(order));
  }
  const mesh::Mesh& old = s.mesh;
  const Index old_cells = old.num_cells();
  const Index old_nodes = old.num_nodes();
  if (static_cast<Index>(fm.cell_level.size()) != old_cells ||
      static_cast<Index>(fm.cell_origin.size()) != old_cells ||
      static_cast<Index>(fm.node_lattice.size()) != old_nodes) {
    throw std::invalid_argument("regrid: the forest topology is not the state's mesh's");
  }
  // Over all ranks: one that holds no cell has an empty array either way.
  const bool has_velocity = mesh::global_any(old, !node_velocity.empty());
  if (has_velocity && static_cast<Index>(node_velocity.size()) != old_nodes) {
    throw std::invalid_argument("regrid: node_velocity is not one per node");
  }
  const mesh::Interval old_owned = old.owned_cells();
  // The nodes by their canonical lattice points; a point of a cell's
  // lattice is found by its own.
  std::unordered_map<LatticePoint, Index, LatticeHash> old_node;
  old_node.reserve(static_cast<std::size_t>(old_nodes));
  for (Index p = 0; p < old_nodes; ++p) old_node.emplace(fm.node_lattice[p], p);
  const auto old_node_at = [&](const LatticePoint& point) {
    const auto it = old_node.find(forest.canonical(point));
    return it == old_node.end() ? Index{-1} : it->second;
  };
  // The old cells by octant (a ghost's relatives are found by their place).
  std::unordered_map<Place, Index, PlaceHash> old_cell;
  old_cell.reserve(static_cast<std::size_t>(old_cells));
  for (Index c = 0; c < old_cells; ++c) {
    old_cell.emplace(Place{fm.cell_origin[c], fm.cell_level[c]}, c);
  }
  const auto old_cell_at = [&](const LatticePoint& origin, int level) {
    const auto it = old_cell.find(Place{origin, level});
    return it == old_cell.end() ? Index{-1} : it->second;
  };
  const remap::Positions from = remap::positions(old);
  // The old cells the flow left non-star, and the node neighborhoods around
  // which a regrid is held off them (below).
  std::vector<char> star(old_cells);
  for (Index c = 0; c < old_cells; ++c) star[c] = cell_is_valid(old, from, c);
  const lagrangian::NodeNeighborhoods old_neighborhoods = lagrangian::node_neighborhoods(old);
  std::vector<int> hold_rings(old_cells, 0);
  const int finest_old = static_cast<int>(mesh::global_max(
      old, fm.cell_level.empty() ? 0L : *std::max_element(fm.cell_level.begin(), fm.cell_level.end())));

  RegridStats stats;
  for (;;) {
    forest::Forest trial = forest;
    const std::vector<forest::Ancestry> ancestry = trial.adapt(flag);
    const bool changed =
        static_cast<Index>(ancestry.size()) != old_owned.size() ||
        std::any_of(ancestry.begin(), ancestry.end(), [](const auto& a) {
          return a.fate != Fate::Kept;
        });
    if (!mesh::global_any(old, changed)) return stats;
    forest::ForestMesh nfm = trial.mesh();
    const Index new_cells = nfm.mesh.num_cells();
    const mesh::Interval new_owned = nfm.mesh.owned_cells();
    // ancestry[i] is new cell new_owned.first + i's, its old indices old
    // cells old_owned.first + old[k].
    const auto ancestry_of = [&](Index d) -> const forest::Ancestry& {
      return ancestry[static_cast<std::size_t>(d - new_owned.first)];
    };

    // Every local cell's fate, a ghost's from its owner.
    std::vector<char> old_fate(old_cells, static_cast<char>(Fate::Kept));
    std::vector<char> new_fate(new_cells, static_cast<char>(Fate::Kept));
    for (Index d = new_owned.first; d < new_owned.last; ++d) {
      const forest::Ancestry& a = ancestry_of(d);
      new_fate[d] = static_cast<char>(a.fate);
      if (a.fate == Fate::Refined) {
        old_fate[old_owned.first + a.old[0]] = static_cast<char>(Fate::Refined);
      }
      if (a.fate == Fate::Coarsened) {
        for (const Index c : a.old) {
          old_fate[old_owned.first + c] = static_cast<char>(Fate::Coarsened);
        }
      }
    }
    mesh::sync_ghost_cells(old, old_fate);
    mesh::sync_ghost_cells(nfm.mesh, new_fate);
    std::unordered_set<LatticePoint, LatticeHash> new_points(nfm.node_lattice.begin(),
                                                             nfm.node_lattice.end());
    // A point that is a node of one mesh and not of the other.
    const auto added_or_removed = [&](const LatticePoint& point) {
      return (old_node_at(point) >= 0) != (new_points.count(forest.canonical(point)) > 0);
    };

    // Preprocessing (Sec. 5.1): Alg. 2, coarse level by coarse level from the
    // coarsest (a coarse cell's corners are never another's moved points of
    // the same or a finer level), each level's moves then sent to the ranks
    // holding the moved nodes as external ones. A node of this rank's cells
    // is moved here as on one rank: every coarse cell moving it, and the
    // children whose corners place it, contain it, so they are local.
    remap::Positions to = from;
    std::vector<Index> moved_by(old_nodes, -1);  // the new coarse cell whose Alg. 2 moved it
    std::vector<Index> coarse;
    for (Index d = 0; d < new_cells; ++d) {
      if (new_fate[d] == static_cast<char>(Fate::Coarsened)) coarse.push_back(d);
    }
    std::stable_sort(coarse.begin(), coarse.end(),
                     [&](Index a, Index b) { return nfm.cell_level[a] < nfm.cell_level[b]; });
    const int coarsest_top = static_cast<int>(mesh::global_max(
        old, coarse.empty() ? -1L : static_cast<long>(nfm.cell_level[coarse.back()])));
    std::size_t next_coarse = 0;
    for (int level = 0; level <= coarsest_top; ++level) {
      for (; next_coarse < coarse.size() && nfm.cell_level[coarse[next_coarse]] == level;
           ++next_coarse) {
        const Index d = coarse[next_coarse];
        const std::int64_t half = forest::octant_length(level + 1);
        // Child k shares the coarse cell's corner k.
        std::array<Index, 8> child;
        for (int k = 0; k < 8; ++k) {
          child[k] = old_cell_at(lattice_point(nfm.cell_origin[d], half,
                                               {k & 1, (k >> 1) & 1, k >> 2}),
                                 level + 1);
        }
        LatticeOffset o;
        for (o[2] = 0; o[2] < 3; ++o[2]) {
          for (o[1] = 0; o[1] < 3; ++o[1]) {
            for (o[0] = 0; o[0] < 3; ++o[0]) {
              if (is_corner(o)) continue;
              const Index p = old_node_at(lattice_point(nfm.cell_origin[d], half, o));
              if (p < 0) continue;
              // The corners around o, those of the children containing it.
              std::array<Vec3, 8> corner{};
              bool local = true;
              for (int k = 0; k < 8; ++k) {
                if (!around(k, o)) continue;
                if (child[k] < 0) {
                  local = false;
                  break;
                }
                corner[k] = node(to, old.cell_nodes_of(child[k])[k]);
              }
              if (!local) continue;  // an external node, sent by its owner
              set_node(to, p, corner_mean(corner, o));
              moved_by[p] = d;
            }
          }
        }
      }
      sync_positions(old, to);
    }
    // Item 3, extended: the unsplit faces of the cells not coarsened whose
    // node set changes, flagged by each cell's rank (a ghost's sides reach
    // beyond this rank's leaves), then moved level by level from the
    // coarsest, so that each cell's corners are final when it reads them (a
    // corner of a cell can be an edge midpoint of a coarser one, never of
    // one as fine).
    std::vector<unsigned char> sides(old_cells, 0);
    for (Index c = old_owned.first; c < old_owned.last; ++c) {
      if (old_fate[c] == static_cast<char>(Fate::Coarsened)) continue;
      const std::int64_t half = forest::octant_length(fm.cell_level[c] + 1);
      const LatticePoint& origin = fm.cell_origin[c];
      for (int l = 0; l < 6; ++l) {
        const SidePoints side = side_points(l);
        const LatticePoint center = lattice_point(origin, half, side.center);
        if (old_node_at(center) >= 0) continue;  // split against four finer cells
        bool changes = added_or_removed(center);
        for (const LatticeOffset& e : side.edge) {
          changes = changes || added_or_removed(lattice_point(origin, half, e));
        }
        if (changes) sides[c] |= static_cast<unsigned char>(1u << l);
      }
    }
    mesh::sync_ghost_cells(old, sides);
    for (int level = 0; level <= finest_old; ++level) {
      for (Index c = 0; c < old_cells; ++c) {
        if (sides[c] == 0 || fm.cell_level[c] != level) continue;
        const std::int64_t half = forest::octant_length(level + 1);
        const LatticePoint& origin = fm.cell_origin[c];
        const std::array<Vec3, 8> corner = octant_corners(old, to, c);
        for (int l = 0; l < 6; ++l) {
          if (!((sides[c] >> l) & 1)) continue;
          for (const LatticeOffset& e : side_points(l).edge) {
            const Index p = old_node_at(lattice_point(origin, half, e));
            if (p >= 0) set_node(to, p, corner_mean(corner, e));
          }
        }
      }
      sync_positions(old, to);
    }
    std::vector<char> moved(old_nodes, 0);
    long moved_count = 0;  // this rank's nodes (mesh::Partition), once over all ranks
    for (Index p = 0; p < old_nodes; ++p) {
      moved[p] = to.x[p] != from.x[p] || to.y[p] != from.y[p] || to.z[p] != from.z[p];
      if (old.owns_node(p)) moved_count += moved[p];
    }
    moved_count = mesh::global_sum(old, moved_count);

    // Guard, on the old mesh: this rank's cells whose nodes moved. One the
    // flow left non-star cannot be swept from (the remap's surrogate
    // prisms), so the regrid is held around it. A family to blame may be
    // another rank's: it is told.
    std::vector<char> refuse(new_cells, 0);
    std::vector<Index> held;
    std::int64_t tangled_by_item3 = sync::kNoFailure;
    for (Index c = old_owned.first; c < old_owned.last; ++c) {
      const mesh::IndexRange nodes = old.cell_nodes_of(c);
      if (std::none_of(nodes.begin(), nodes.end(), [&](Index p) { return moved[p] != 0; })) continue;
      if (!star[c]) {
        held.push_back(c);
        continue;
      }
      if (cell_is_valid(old, to, c)) continue;
      bool blamed = false;
      for (const Index p : nodes) {
        if (moved[p] && moved_by[p] >= 0) {
          refuse[moved_by[p]] = 1;
          blamed = true;
        }
      }
      if (!blamed && tangled_by_item3 == sync::kNoFailure) tangled_by_item3 = old.global_cell(c);
    }
    if (nfm.mesh.partition) sync::ghosts_to_owners_or(nfm.mesh.partition->cells, refuse);

    // The new mesh, Alg. 1's positions. A node of this rank's new cells is
    // placed here (the old node at its point, or the refined parent whose
    // lattice it is on, contains it, so it is local); the others are their
    // owners'.
    mesh::Mesh nm = std::move(nfm.mesh);
    nfm.mesh = mesh::Mesh{};
    const Index new_nodes = nm.num_nodes();
    constexpr double kUnset = std::numeric_limits<double>::quiet_NaN();
    std::vector<Vec3> xn(new_nodes, Vec3{kUnset, kUnset, kUnset});
    std::vector<Vec3> vn(has_velocity ? new_nodes : 0);
    std::vector<char> placed(new_nodes, 0);
    for (Index p = 0; p < new_nodes; ++p) {
      const Index q = old_node_at(nfm.node_lattice[p]);
      if (q < 0) continue;
      xn[p] = node(to, q);
      if (has_velocity) vn[p] = node_velocity[q];
      placed[p] = 1;
    }
    for (Index d = 0; d < new_cells; ++d) {
      if (new_fate[d] != static_cast<char>(Fate::Refined)) continue;
      const int level = nfm.cell_level[d] - 1;
      const std::int64_t len = forest::octant_length(level);
      const LatticePoint& o = nfm.cell_origin[d];
      const Index c = old_cell_at({o[0] / len * len, o[1] / len * len, o[2] / len * len}, level);
      if (c < 0) continue;
      const std::array<Vec3, 8> corner = octant_corners(old, to, c);
      std::array<Vec3, 8> corner_v{};
      if (has_velocity) corner_v = corner_velocities(old, node_velocity, c);
      const std::int64_t half = forest::octant_length(fm.cell_level[c] + 1);
      const LatticePoint& origin = fm.cell_origin[c];
      // d's corners, on c's lattice at d's offset (both in their block's
      // lattice) plus theirs. Its other nodes are off it: each is a hanging
      // node of d, the corner of a finer new cell next to it, the child of
      // an old neighbor one level finer than c refined in the same regrid;
      // that parent's lattice places it.
      const mesh::IndexRange d_nodes = nm.cell_nodes_of(d);
      for (int k = 0; k < 8; ++k) {
        const Index p = d_nodes[k];
        if (placed[p]) continue;
        LatticeOffset off;
        for (int a = 0; a < 3; ++a) {
          off[a] = static_cast<int>((o[a] - origin[a]) / half) + ((k >> a) & 1);
        }
        xn[p] = corner_mean(corner, off);
        if (has_velocity) vn[p] = corner_mean(corner_v, off);
        placed[p] = 1;
      }
    }
    bool unplaced = false;
    for (Index p = 0; p < new_nodes; ++p) {
      unplaced = unplaced || (!placed[p] && nm.internal_node(p));
    }
    if (mesh::global_any(old, unplaced)) {
      throw std::logic_error("regrid: a new node neither old nor in a refined cell");
    }
    mesh::sync_external_nodes(nm, xn);
    if (has_velocity) mesh::sync_external_nodes(nm, vn);
    for (Index p = 0; p < new_nodes; ++p) {
      nm.node_x[p] = xn[p][0];
      nm.node_y[p] = xn[p][1];
      nm.node_z[p] = xn[p][2];
    }
    const remap::Positions xnew = remap::positions(nm);

    // Guard, on the new mesh, this rank's cells. A kept cell with the same
    // nodes at the same positions as before is skipped: the regrid neither
    // sweeps nor remaps it, and the flow may have made it non-star (a
    // Lagrangian cell near Sedov's center), which the step allows.
    auto untouched = [&](Index d) {
      if (ancestry_of(d).fate != Fate::Kept) return false;
      const mesh::IndexRange a = nm.cell_nodes_of(d);
      const mesh::IndexRange b = old.cell_nodes_of(old_owned.first + ancestry_of(d).old[0]);
      if (a.size() != b.size()) return false;
      for (Index k = 0; k < a.size(); ++k) {
        if (node(xnew, a[k]) != node(from, b[k])) return false;
      }
      return true;
    };
    std::int64_t tangled_new = sync::kNoFailure;
    std::string tangled_new_message;
    for (Index d = new_owned.first; d < new_owned.last; ++d) {
      if (untouched(d) || cell_is_valid(nm, xnew, d)) continue;
      if (ancestry_of(d).fate == Fate::Coarsened) {
        refuse[d] = 1;
      } else if (tangled_new == sync::kNoFailure) {
        tangled_new = nm.global_cell(d);
        tangled_new_message = "regrid: new cell " + std::to_string(tangled_new) +
                              (ancestry_of(d).fate == Fate::Refined ? " (a refined cell's child)"
                                                                    : " (a kept cell)") +
                              " is tangled";
      }
    }
    const long held_count = mesh::global_sum(old, static_cast<long>(held.size()));
    if (held_count > 0) {
      // No flag within 2 node neighborhoods of each such cell, one more
      // each time it comes back (a balance refining from further out): each
      // cell's reach, the most rings it is within of a held cell less its
      // distance, spread one neighborhood per round over all ranks.
      std::int64_t stuck = sync::kNoFailure;
      std::vector<long> reach(old_cells, -1);
      long widest = 0;
      for (const Index c : held) {
        const int rings = ++hold_rings[c] + 1;
        if (rings > kMaxHoldRings && stuck == sync::kNoFailure) stuck = old.global_cell(c);
        reach[c] = rings;
        widest = std::max(widest, static_cast<long>(rings));
      }
      const std::optional<std::string> failure = mesh::first_failure(
          old, stuck, "regrid: cannot keep the nodes of non-star cell " + std::to_string(stuck) +
                     " in place");
      if (failure) throw std::runtime_error(*failure);
      widest = mesh::global_max(old, widest);
      for (long r = 0; r < widest; ++r) {
        mesh::sync_ghost_cells(old, reach);
        std::vector<long> wider = reach;
        for (Index a = old_owned.first; a < old_owned.last; ++a) {
          for (const Index b : old_neighborhoods[a]) wider[a] = std::max(wider[a], reach[b] - 1);
        }
        reach = std::move(wider);
      }
      for (Index a = old_owned.first; a < old_owned.last; ++a) {
        if (reach[a] >= 0) flag[a - old_owned.first] = 0;
      }
      stats.held += held_count;
      continue;
    }
    long refused = 0;
    for (Index d = new_owned.first; d < new_owned.last; ++d) refused += refuse[d];
    refused = mesh::global_sum(old, refused);
    if (refused > 0) {
      for (Index d = new_owned.first; d < new_owned.last; ++d) {
        if (!refuse[d]) continue;
        for (const Index c : ancestry_of(d).old) flag[c] = 0;
      }
      stats.refused += refused;
      continue;
    }
    std::optional<std::string> failure = mesh::first_failure(
        old, tangled_by_item3, "regrid: moving the edge-hanging nodes of its faces onto their "
                          "edges' midpoints tangles cell " +
                              std::to_string(tangled_by_item3));
    if (failure) throw std::runtime_error(*failure);
    failure = mesh::first_failure(old, tangled_new, tangled_new_message);
    if (failure) throw std::runtime_error(*failure);

    // The preprocessing remap, on the old topology.
    const lagrangian::NodeNeighborhoods& neighborhoods = old_neighborhoods;
    if (moved_count > 0) {
      const remap::RemapStats rs = remap::remap(s, to, bcs, order, neighborhoods);
      stats.ale_substeps += rs.substeps;
      stats.moved_nodes += moved_count;
    }

    // The AMR remap (Sec. 5.2), on this rank's new cells (each is made of
    // this rank's old cells: leaves do not change rank in a regrid).
    bool refines = false;
    for (Index d = new_owned.first; d < new_owned.last; ++d) {
      refines = refines || ancestry_of(d).fate == Fate::Refined;
    }
    refines = mesh::global_any(old, refines);
    const remap::Reconstruction rec =
        remap::reconstruct(s, bcs, refines ? order : 1, neighborhoods);
    const remap::CellGeometry geom = remap::cell_geometry(nm);
    std::vector<remap::Values> total(new_cells);
    std::vector<std::array<Index, 8>> children(old_cells);
    long coarsened = 0, refined = 0, first_order = 0;
    for (Index d = new_owned.first; d < new_owned.last; ++d) {
      const forest::Ancestry& a = ancestry_of(d);
      if (a.fate == Fate::Kept) total[d] = rec.total[old_owned.first + a.old[0]];
      if (a.fate == Fate::Refined) children[old_owned.first + a.old[0]][a.child] = d;
      if (a.fate == Fate::Coarsened) {
        total[d] = remap::Values{};
        for (const Index c : a.old) {
          for (int q = 0; q < remap::kQuantities; ++q) {
            total[d][q] += rec.total[old_owned.first + c][q];
          }
        }
        ++coarsened;
      }
    }
    for (Index c = old_owned.first; c < old_owned.last; ++c) {
      if (old_fate[c] != static_cast<char>(Fate::Refined)) continue;
      ++refined;
      const std::array<Index, 8>& kids = children[c];
      double volume = 0.0;
      Vec3 moment = {0.0, 0.0, 0.0};
      for (const Index d : kids) {
        volume += geom.volume[d];
        for (int k = 0; k < 3; ++k) moment[k] += geom.volume[d] * geom.centroid[d][k];
      }
      const Vec3 mean = {moment[0] / volume, moment[1] / volume, moment[2] / volume};
      for (const Index d : kids) {
        const double w = geom.volume[d] / volume;
        for (int q = 0; q < remap::kQuantities; ++q) total[d][q] = rec.total[c][q] * w;
      }
      if (order != 2) continue;
      // Second order, within the old values' range over C(P(c)).
      const std::vector<remap::Values>& rho = rec.per_volume;
      double r_lo = rho[c][remap::kMass], r_hi = r_lo;
      double e_lo = rho[c][remap::kInternal], e_hi = e_lo;
      for (const Index n : neighborhoods[c]) {
        r_lo = std::min(r_lo, rho[n][remap::kMass]);
        r_hi = std::max(r_hi, rho[n][remap::kMass]);
        e_lo = std::min(e_lo, rho[n][remap::kInternal]);
        e_hi = std::max(e_hi, rho[n][remap::kInternal]);
      }
      std::array<remap::Values, 8> second;
      bool bounded = true;
      for (int k = 0; k < 8; ++k) {
        const Index d = kids[k];
        const double v = geom.volume[d];
        const Vec3 offset = sub(geom.centroid[d], mean);
        for (int q = 0; q < remap::kQuantities; ++q) {
          second[k][q] = total[d][q] + v * dot(rec.gradient[c][q], offset);
        }
        const remap::Values& t = second[k];
        const Vec3 P = {t[remap::kMomentumX], t[remap::kMomentumY], t[remap::kMomentumZ]};
        const double m = t[remap::kMass];
        const double r_tol = kBoundRoundoff * r_hi * v;
        if (!(m >= r_lo * v - r_tol && m <= r_hi * v + r_tol)) {
          bounded = false;
          continue;
        }
        const double e = t[remap::kInternal] + t[remap::kKinetic] - 0.5 * dot(P, P) / m;
        const double e_tol = kBoundRoundoff * std::abs(e_hi) * v;
        if (!(e >= e_lo * v - e_tol && e <= e_hi * v + e_tol)) bounded = false;
      }
      if (!bounded) {
        ++first_order;
        continue;
      }
      for (int k = 0; k < 8; ++k) total[kids[k]] = second[k];
    }
    stats.coarsened += mesh::global_sum(old, coarsened);
    stats.refined += mesh::global_sum(old, refined);
    stats.first_order += mesh::global_sum(old, first_order);

    // The new state (Eq. 26: E_corr + |P|^2 / (2 m) = E + K), a ghost's its
    // owner's.
    s.mesh = std::move(nm);
    s.mass.assign(new_cells, 0.0);
    s.vel_x.assign(new_cells, 0.0);
    s.vel_y.assign(new_cells, 0.0);
    s.vel_z.assign(new_cells, 0.0);
    s.total_energy.assign(new_cells, 0.0);
    for (Index d = new_owned.first; d < new_owned.last; ++d) {
      const remap::Values& t = total[d];
      s.mass[d] = t[remap::kMass];
      s.vel_x[d] = t[remap::kMomentumX] / t[remap::kMass];
      s.vel_y[d] = t[remap::kMomentumY] / t[remap::kMass];
      s.vel_z[d] = t[remap::kMomentumZ] / t[remap::kMass];
      s.total_energy[d] = (t[remap::kInternal] + t[remap::kKinetic]) / t[remap::kMass];
    }
    lagrangian::sync_ghost_state(s);
    if (has_velocity) node_velocity = std::move(vn);
    forest = std::move(trial);
    fm = std::move(nfm);
    return stats;
  }
}

void repartition(forest::Forest& forest, forest::ForestMesh& fm, lagrangian::HydroState& s,
                 std::vector<Vec3>& node_velocity) {
  const mesh::Mesh& m = s.mesh;
  if (!m.partition) return;
  // Over all ranks: one that holds no cell has an empty array either way.
  const bool has_velocity = mesh::global_any(m, !node_velocity.empty());
  // Each of this rank's cells carries its state, then its nodes' positions
  // (and velocities), in its node order, which is its order on any rank.
  std::vector<std::vector<unsigned char>> data;
  data.reserve(static_cast<std::size_t>(m.owned_cells().size()));
  std::vector<double> values;
  for (const Index c : m.owned_cells()) {
    values = {s.mass[c], s.vel_x[c], s.vel_y[c], s.vel_z[c], s.total_energy[c]};
    for (const Index p : m.cell_nodes_of(c)) {
      values.insert(values.end(), {m.node_x[p], m.node_y[p], m.node_z[p]});
      if (has_velocity) {
        values.insert(values.end(), node_velocity[p].begin(), node_velocity[p].end());
      }
    }
    const auto* bytes = reinterpret_cast<const unsigned char*>(values.data());
    data.emplace_back(bytes, bytes + values.size() * sizeof(double));
  }
  const std::vector<std::vector<unsigned char>> moved = forest.partition(data);
  fm = forest.mesh();
  lagrangian::HydroState t;
  t.mesh = std::move(fm.mesh);
  fm.mesh = mesh::Mesh{};
  const mesh::Mesh& nm = t.mesh;
  const Index cells = nm.num_cells();
  t.mass.assign(cells, 0.0);
  t.vel_x.assign(cells, 0.0);
  t.vel_y.assign(cells, 0.0);
  t.vel_z.assign(cells, 0.0);
  t.total_energy.assign(cells, 0.0);
  std::vector<Vec3> velocity(has_velocity ? nm.num_nodes() : 0);
  const int per_node = has_velocity ? 6 : 3;
  for (const Index c : nm.owned_cells()) {
    const std::vector<unsigned char>& bytes =
        moved[static_cast<std::size_t>(c - nm.owned_cells().first)];
    const mesh::IndexRange nodes = nm.cell_nodes_of(c);
    if (bytes.size() != (5 + static_cast<std::size_t>(per_node) * nodes.size()) * sizeof(double)) {
      throw std::logic_error("repartition: a cell's data does not match its nodes");
    }
    values.resize(bytes.size() / sizeof(double));
    std::memcpy(values.data(), bytes.data(), bytes.size());
    t.mass[c] = values[0];
    t.vel_x[c] = values[1];
    t.vel_y[c] = values[2];
    t.vel_z[c] = values[3];
    t.total_energy[c] = values[4];
    std::size_t at = 5;
    for (const Index p : nodes) {
      t.mesh.node_x[p] = values[at];
      t.mesh.node_y[p] = values[at + 1];
      t.mesh.node_z[p] = values[at + 2];
      if (has_velocity) velocity[p] = {values[at + 3], values[at + 4], values[at + 5]};
      at += static_cast<std::size_t>(per_node);
    }
  }
  std::vector<Vec3> x(nm.num_nodes());
  for (Index p = 0; p < nm.num_nodes(); ++p) x[p] = {nm.node_x[p], nm.node_y[p], nm.node_z[p]};
  mesh::sync_external_nodes(nm, x);
  for (Index p = 0; p < nm.num_nodes(); ++p) {
    t.mesh.node_x[p] = x[p][0];
    t.mesh.node_y[p] = x[p][1];
    t.mesh.node_z[p] = x[p][2];
  }
  if (has_velocity) mesh::sync_external_nodes(nm, velocity);
  lagrangian::sync_ghost_state(t);
  s = std::move(t);
  node_velocity = std::move(velocity);
}

}  // namespace hydro::amr
