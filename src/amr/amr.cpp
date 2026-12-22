#include "amr.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "limiter.hpp"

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
    bool around = true;
    for (int d = 0; d < 3; ++d) {
      const int bit = (k >> d) & 1;
      if ((o[d] == 0 && bit) || (o[d] == 2 && !bit)) around = false;
    }
    if (!around) continue;
    for (int d = 0; d < 3; ++d) sum[d] += corner[k][d];
    ++count;
  }
  const double scale = 1.0 / count;  // a power of 2: exact
  return {sum[0] * scale, sum[1] * scale, sum[2] * scale};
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

RegridStats regrid(forest::Forest& forest, forest::ForestMesh& fm,
                   const mesh::StructuredMeshSpec& spec, lagrangian::HydroState& s,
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
  const bool has_velocity = !node_velocity.empty();
  if (has_velocity && static_cast<Index>(node_velocity.size()) != old_nodes) {
    throw std::invalid_argument("regrid: node_velocity is not one per node");
  }
  std::unordered_map<LatticePoint, Index, LatticeHash> old_node;
  old_node.reserve(static_cast<std::size_t>(old_nodes));
  for (Index p = 0; p < old_nodes; ++p) old_node.emplace(fm.node_lattice[p], p);
  const auto old_node_at = [&](const LatticePoint& point) {
    const auto it = old_node.find(point);
    return it == old_node.end() ? Index{-1} : it->second;
  };
  const remap::Positions from = remap::positions(old);
  // The old cells the flow left non-star, and the node neighborhoods around
  // which a regrid is held off them (below).
  std::vector<char> star(old_cells);
  for (Index c = 0; c < old_cells; ++c) star[c] = cell_is_valid(old, from, c);
  const lagrangian::NodeNeighborhoods old_neighborhoods = lagrangian::node_neighborhoods(old);
  std::vector<int> hold_rings(old_cells, 0);

  RegridStats stats;
  for (;;) {
    forest::Forest trial = forest;
    const std::vector<forest::Ancestry> ancestry = trial.adapt(flag);
    const auto new_cells = static_cast<Index>(ancestry.size());
    const bool changed =
        new_cells != old_cells || std::any_of(ancestry.begin(), ancestry.end(), [](const auto& a) {
          return a.fate != Fate::Kept;
        });
    if (!changed) return stats;
    forest::ForestMesh nfm = trial.mesh(spec);

    std::vector<Fate> old_fate(old_cells, Fate::Kept);
    for (const forest::Ancestry& a : ancestry) {
      if (a.fate == Fate::Refined) old_fate[a.old[0]] = Fate::Refined;
      if (a.fate == Fate::Coarsened) {
        for (const Index c : a.old) old_fate[c] = Fate::Coarsened;
      }
    }
    std::unordered_set<LatticePoint, LatticeHash> new_points(nfm.node_lattice.begin(),
                                                             nfm.node_lattice.end());
    // A point that is a node of one mesh and not of the other.
    const auto added_or_removed = [&](const LatticePoint& point) {
      return (old_node_at(point) >= 0) != (new_points.count(point) > 0);
    };

    // Preprocessing (Sec. 5.1): Alg. 2, coarse level by coarse level from the
    // coarsest (a coarse cell's corners are never another's moved points of
    // the same or a finer level).
    remap::Positions to = from;
    std::vector<Index> moved_by(old_nodes, -1);  // the coarse cell whose Alg. 2 moved it
    std::vector<Index> coarse;
    for (Index d = 0; d < new_cells; ++d) {
      if (ancestry[d].fate == Fate::Coarsened) coarse.push_back(d);
    }
    std::stable_sort(coarse.begin(), coarse.end(),
                     [&](Index a, Index b) { return nfm.cell_level[a] < nfm.cell_level[b]; });
    for (const Index d : coarse) {
      std::array<Vec3, 8> corner;
      for (int k = 0; k < 8; ++k) corner[k] = node(to, old.cell_nodes_of(ancestry[d].old[k])[k]);
      const std::int64_t half = forest::octant_length(nfm.cell_level[d] + 1);
      LatticeOffset o;
      for (o[2] = 0; o[2] < 3; ++o[2]) {
        for (o[1] = 0; o[1] < 3; ++o[1]) {
          for (o[0] = 0; o[0] < 3; ++o[0]) {
            if (is_corner(o)) continue;
            const Index p = old_node_at(lattice_point(nfm.cell_origin[d], half, o));
            if (p < 0) continue;
            set_node(to, p, corner_mean(corner, o));
            moved_by[p] = d;
          }
        }
      }
    }
    // Item 3, extended: the unsplit faces of the cells not coarsened whose
    // node set changes.
    for (Index c = 0; c < old_cells; ++c) {
      if (old_fate[c] == Fate::Coarsened) continue;
      const std::int64_t half = forest::octant_length(fm.cell_level[c] + 1);
      const LatticePoint& origin = fm.cell_origin[c];
      const std::array<Vec3, 8> corner = octant_corners(old, to, c);
      for (int l = 0; l < 6; ++l) {
        const SidePoints side = side_points(l);
        const LatticePoint center = lattice_point(origin, half, side.center);
        if (old_node_at(center) >= 0) continue;  // split against four finer cells
        bool changes = added_or_removed(center);
        for (const LatticeOffset& e : side.edge) {
          changes = changes || added_or_removed(lattice_point(origin, half, e));
        }
        if (!changes) continue;
        for (const LatticeOffset& e : side.edge) {
          const Index p = old_node_at(lattice_point(origin, half, e));
          if (p >= 0) set_node(to, p, corner_mean(corner, e));
        }
      }
    }
    std::vector<char> moved(old_nodes, 0);
    long moved_count = 0;
    for (Index p = 0; p < old_nodes; ++p) {
      moved[p] = to.x[p] != from.x[p] || to.y[p] != from.y[p] || to.z[p] != from.z[p];
      moved_count += moved[p];
    }

    // Guard, on the old mesh: the cells whose nodes moved. One the flow left
    // non-star cannot be swept from (the remap's surrogate prisms), so the
    // regrid is held around it.
    std::vector<char> refuse(new_cells, 0);
    std::vector<Index> held;
    Index tangled_by_item3 = -1;
    for (Index c = 0; c < old_cells; ++c) {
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
      if (!blamed && tangled_by_item3 < 0) tangled_by_item3 = c;
    }

    // The new mesh, Alg. 1's positions.
    mesh::Mesh nm = std::move(nfm.mesh);
    nfm.mesh = mesh::Mesh{};
    const Index new_nodes = nm.num_nodes();
    constexpr double kUnset = std::numeric_limits<double>::quiet_NaN();
    remap::Positions xn{std::vector<double>(new_nodes, kUnset),
                        std::vector<double>(new_nodes, kUnset),
                        std::vector<double>(new_nodes, kUnset)};
    std::vector<Vec3> vn(has_velocity ? new_nodes : 0);
    std::vector<char> placed(new_nodes, 0);
    for (Index p = 0; p < new_nodes; ++p) {
      const Index q = old_node_at(nfm.node_lattice[p]);
      if (q < 0) continue;
      set_node(xn, p, node(to, q));
      if (has_velocity) vn[p] = node_velocity[q];
      placed[p] = 1;
    }
    for (Index d = 0; d < new_cells; ++d) {
      if (ancestry[d].fate != Fate::Refined) continue;
      const Index c = ancestry[d].old[0];
      const std::array<Vec3, 8> corner = octant_corners(old, to, c);
      std::array<Vec3, 8> corner_v{};
      if (has_velocity) corner_v = corner_velocities(old, node_velocity, c);
      const std::int64_t half = forest::octant_length(fm.cell_level[c] + 1);
      const LatticePoint& origin = fm.cell_origin[c];
      for (const Index p : nm.cell_nodes_of(d)) {
        if (placed[p]) continue;
        LatticeOffset o;
        bool on_lattice = true;
        for (int k = 0; k < 3; ++k) {
          const std::int64_t delta = nfm.node_lattice[p][k] - origin[k];
          if (delta % half != 0 || delta < 0 || delta > 2 * half) on_lattice = false;
          o[k] = static_cast<int>(delta / half);
        }
        // Off c's lattice: a hanging node of d, the corner of a finer new
        // cell next to it, the child of an old neighbor one level finer than
        // c refined in the same regrid; that parent's lattice places it.
        if (!on_lattice) continue;
        set_node(xn, p, corner_mean(corner, o));
        if (has_velocity) vn[p] = corner_mean(corner_v, o);
        placed[p] = 1;
      }
    }
    if (std::find(placed.begin(), placed.end(), 0) != placed.end()) {
      throw std::logic_error("regrid: a new node neither old nor in a refined cell");
    }
    nm.node_x = xn.x;
    nm.node_y = xn.y;
    nm.node_z = xn.z;

    // Guard, on the new mesh. A kept cell with the same nodes at the same
    // positions as before is skipped: the regrid neither sweeps nor remaps
    // it, and the flow may have made it non-star (a Lagrangian cell near
    // Sedov's center), which the step allows.
    auto untouched = [&](Index d) {
      if (ancestry[d].fate != Fate::Kept) return false;
      const mesh::IndexRange a = nm.cell_nodes_of(d);
      const mesh::IndexRange b = old.cell_nodes_of(ancestry[d].old[0]);
      if (a.size() != b.size()) return false;
      for (Index k = 0; k < a.size(); ++k) {
        if (node(xn, a[k]) != node(from, b[k])) return false;
      }
      return true;
    };
    Index tangled_new = -1;
    for (Index d = 0; d < new_cells; ++d) {
      if (untouched(d) || cell_is_valid(nm, xn, d)) continue;
      if (ancestry[d].fate == Fate::Coarsened) {
        refuse[d] = 1;
      } else if (tangled_new < 0) {
        tangled_new = d;
      }
    }
    if (!held.empty()) {
      // No flag within 2 node neighborhoods of each such cell, one more
      // each time it comes back (a balance refining from further out).
      for (const Index c : held) {
        const int rings = ++hold_rings[c] + 1;
        if (rings > kMaxHoldRings) {
          throw std::runtime_error("regrid: cannot keep the nodes of non-star cell " +
                                   std::to_string(c) + " in place");
        }
        std::vector<Index> ring = {c};
        std::vector<char> seen(old_cells, 0);
        seen[c] = 1;
        for (int r = 0; r <= rings; ++r) {
          std::vector<Index> next;
          for (const Index a : ring) {
            flag[a] = 0;
            for (const Index b : old_neighborhoods[a]) {
              if (!seen[b]) {
                seen[b] = 1;
                next.push_back(b);
              }
            }
          }
          ring = std::move(next);
        }
      }
      stats.held += static_cast<long>(held.size());
      continue;
    }
    const long refused = std::count(refuse.begin(), refuse.end(), char{1});
    if (refused > 0) {
      for (Index d = 0; d < new_cells; ++d) {
        if (!refuse[d]) continue;
        for (const Index c : ancestry[d].old) flag[c] = 0;
      }
      stats.refused += refused;
      continue;
    }
    if (tangled_by_item3 >= 0) {
      throw std::runtime_error("regrid: moving the edge-hanging nodes of its faces onto their "
                               "edges' midpoints tangles cell " +
                               std::to_string(tangled_by_item3));
    }
    if (tangled_new >= 0) {
      throw std::runtime_error("regrid: new cell " + std::to_string(tangled_new) +
                               (ancestry[tangled_new].fate == Fate::Refined
                                    ? " (a refined cell's child)"
                                    : " (a kept cell)") +
                               " is tangled");
    }

    // The preprocessing remap, on the old topology.
    const lagrangian::NodeNeighborhoods& neighborhoods = old_neighborhoods;
    if (moved_count > 0) {
      const remap::RemapStats rs = remap::remap(s, to, bcs, order, neighborhoods);
      stats.ale_substeps += rs.substeps;
      stats.moved_nodes += moved_count;
    }

    // The AMR remap (Sec. 5.2).
    const bool refines = std::any_of(ancestry.begin(), ancestry.end(),
                                     [](const auto& a) { return a.fate == Fate::Refined; });
    const remap::Reconstruction rec = remap::reconstruct(s, bcs, refines ? order : 1, neighborhoods);
    const remap::CellGeometry geom = remap::cell_geometry(nm);
    std::vector<remap::Values> total(new_cells);
    std::vector<std::array<Index, 8>> children(old_cells);
    for (Index d = 0; d < new_cells; ++d) {
      const forest::Ancestry& a = ancestry[d];
      if (a.fate == Fate::Kept) total[d] = rec.total[a.old[0]];
      if (a.fate == Fate::Refined) children[a.old[0]][a.child] = d;
      if (a.fate == Fate::Coarsened) {
        total[d] = remap::Values{};
        for (const Index c : a.old) {
          for (int q = 0; q < remap::kQuantities; ++q) total[d][q] += rec.total[c][q];
        }
        ++stats.coarsened;
      }
    }
    for (Index c = 0; c < old_cells; ++c) {
      if (old_fate[c] != Fate::Refined) continue;
      ++stats.refined;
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
        ++stats.first_order;
        continue;
      }
      for (int k = 0; k < 8; ++k) total[kids[k]] = second[k];
    }

    // The new state (Eq. 26: E_corr + |P|^2 / (2 m) = E + K).
    s.mesh = std::move(nm);
    s.mass.resize(new_cells);
    s.vel_x.resize(new_cells);
    s.vel_y.resize(new_cells);
    s.vel_z.resize(new_cells);
    s.total_energy.resize(new_cells);
    for (Index d = 0; d < new_cells; ++d) {
      const remap::Values& t = total[d];
      s.mass[d] = t[remap::kMass];
      s.vel_x[d] = t[remap::kMomentumX] / t[remap::kMass];
      s.vel_y[d] = t[remap::kMomentumY] / t[remap::kMass];
      s.vel_z[d] = t[remap::kMomentumZ] / t[remap::kMass];
      s.total_energy[d] = (t[remap::kInternal] + t[remap::kKinetic]) / t[remap::kMass];
    }
    if (has_velocity) node_velocity = std::move(vn);
    forest = std::move(trial);
    fm = std::move(nfm);
    return stats;
  }
}

}  // namespace hydro::amr
