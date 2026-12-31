#include "forest.hpp"

#include <p8est.h>
#include <p8est_bits.h>
#include <p8est_communication.h>
#include <p8est_connectivity.h>
#include <p8est_ghost.h>
#include <p8est_iterate.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include "sync.hpp"

namespace hydro::forest {

static_assert(kRootLength == P8EST_ROOT_LEN, "forest.hpp's kRootLength is not p4est's");
static_assert(kMaxLevel == P8EST_QMAXLEVEL, "forest.hpp's kMaxLevel is not p4est's");

// The blocks (Forest's layout): their lattices, their trees, and which of
// their sides, edges and corners other blocks share; p4est's connectivity,
// owned.
struct Forest::Layout {
  std::vector<Block> blocks;
  std::vector<std::int64_t> block_x0;          // each block's lattice x origin
  std::vector<std::vector<p4est_topidx_t>> tree_at;  // per block, by i + n0 (j + n1 k)
  std::vector<int> tree_block;                 // each tree's block
  std::vector<std::array<int, 3>> tree_brick;  // and its (i, j, k) in the block
  // Per block, whether another block has every corner name of each part of
  // its box: part sum_a s_a 3^a, s_a 0 at the low end of axis a, 2 at the
  // high one, 1 between (13 the inside); and whether any block's is.
  std::vector<std::array<bool, 27>> shared;
  bool any_shared = false;
  p8est_connectivity_t* conn = nullptr;

  Layout() = default;
  Layout(const Layout&) = delete;
  Layout& operator=(const Layout&) = delete;
  ~Layout() {
    if (conn != nullptr) p8est_connectivity_destroy(conn);
  }
};

namespace {

// p4est logs every collective call by default; only errors are kept.
void init_p4est_once() {
  static std::once_flag once;
  std::call_once(once, [] {
    sc_set_log_defaults(nullptr, nullptr, SC_LP_ERROR);
    p4est_init(nullptr, SC_LP_ERROR);
  });
}

// What refine_tree asks of the refine callback, through user_pointer.
struct RefineTarget {
  p4est_topidx_t tree;
  int level;
};

int refine_in_tree(p8est_t* p8est, p4est_topidx_t which_tree,
                   p8est_quadrant_t* quadrant) {
  const auto* target = static_cast<const RefineTarget*>(p8est->user_pointer);
  return which_tree == target->tree && quadrant->level < target->level;
}

// What refine_trees asks: each tree's level, through user_pointer.
int refine_to_tree_level(p8est_t* p8est, p4est_topidx_t which_tree,
                         p8est_quadrant_t* quadrant) {
  const auto* level = static_cast<const std::vector<int>*>(p8est->user_pointer);
  return quadrant->level < (*level)[static_cast<std::size_t>(which_tree)];
}

void count_volume(p8est_iter_volume_info_t* info, void* user_data) {
  auto* counts = static_cast<std::vector<std::int64_t>*>(user_data);
  const auto level = static_cast<std::size_t>(info->quad->level);
  if (counts->size() <= level) counts->resize(level + 1, 0);
  ++(*counts)[level];
}

void count_face(p8est_iter_face_info_t* info, void* user_data) {
  auto* counts = static_cast<FaceCounts*>(user_data);
  if (info->sides.elem_count == 1) {
    ++counts->boundary;
    return;
  }
  const auto* sides = reinterpret_cast<const p8est_iter_face_side_t*>(info->sides.array);
  if (sides[0].is_hanging || sides[1].is_hanging) {
    ++counts->hanging;
  } else {
    ++counts->conforming;
  }
}

// An octant's local face l's corners (p4est corner numbers), by the
// right-hand rule with the normal out of the octant (mesh.hpp). p4est's own
// p8est_face_corners lists them in z-order, which is not a cycle.
constexpr std::array<std::array<int, 4>, P8EST_FACES> kOctantFaceCorners = {{
    {0, 4, 6, 2},  // -x
    {1, 3, 7, 5},  // +x
    {0, 1, 5, 4},  // -y
    {2, 6, 7, 3},  // +y
    {0, 2, 3, 1},  // -z
    {4, 5, 7, 6},  // +z
}};

// A point of the brick's lattice, in units of P8EST_ROOT_LEN per tree: a
// tree's octant at (x, y, z) of tree (i, j, k) is at (i ROOT_LEN + x, ...).
// Every brick tree has the same orientation, so this is one coordinate
// system for the whole forest.
struct Lattice {
  std::int64_t x, y, z;
  bool operator==(const Lattice& o) const { return x == o.x && y == o.y && z == o.z; }
};

struct LatticeHash {
  std::size_t operator()(const Lattice& p) const {
    std::uint64_t h = static_cast<std::uint64_t>(p.x) * 0x9E3779B97F4A7C15ULL;
    h ^= static_cast<std::uint64_t>(p.y) * 0xC2B2AE3D27D4EB4FULL + (h << 6) + (h >> 2);
    h ^= static_cast<std::uint64_t>(p.z) * 0x165667B19E3779F9ULL + (h << 6) + (h >> 2);
    return static_cast<std::size_t>(h);
  }
};

Lattice midpoint(const Lattice& a, const Lattice& b) {
  return {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
}

std::int64_t coordinate(const Lattice& p, int axis) {
  return axis == 0 ? p.x : axis == 1 ? p.y : p.z;
}

bool operator<(const Lattice& a, const Lattice& b) {
  return a.x != b.x ? a.x < b.x : a.y != b.y ? a.y < b.y : a.z < b.z;
}

using Layout = Forest::Layout;

// The lattice point of a point of tree t at q (its coordinates in the tree).
Lattice tree_lattice(const Layout& L, p4est_topidx_t t, const p4est_qcoord_t* q) {
  const auto& brick = L.tree_brick[t];
  return {L.block_x0[L.tree_block[t]] + std::int64_t{brick[0]} * P8EST_ROOT_LEN + q[0],
          std::int64_t{brick[1]} * P8EST_ROOT_LEN + q[1],
          std::int64_t{brick[2]} * P8EST_ROOT_LEN + q[2]};
}

// The lattice point of an octant's first corner.
Lattice octant_origin(const Layout& L, p4est_topidx_t t, const p8est_quadrant_t& q) {
  const p4est_qcoord_t xyz[3] = {q.x, q.y, q.z};
  return tree_lattice(L, t, xyz);
}

// The block whose lattice holds p, and p in it (from its first corner).
// Throws std::invalid_argument if no block's does.
std::pair<int, Lattice> block_point(const Layout& L, const Lattice& p) {
  const auto after = std::upper_bound(L.block_x0.begin(), L.block_x0.end(), p.x);
  const int b = static_cast<int>(after - L.block_x0.begin()) - 1;
  const Lattice local = {p.x - (b >= 0 ? L.block_x0[b] : 0), p.y, p.z};
  bool inside = b >= 0;
  for (int a = 0; inside && a < 3; ++a) {
    const std::int64_t u = coordinate(local, a);
    inside = u >= 0 && u <= std::int64_t{L.blocks[b].trees[a]} * P8EST_ROOT_LEN;
  }
  if (!inside) throw std::invalid_argument("Forest: a lattice point in no block");
  return {b, local};
}

// The part of its block's box a point of the block is on (Layout::shared).
int box_part(const Block& block, const Lattice& local) {
  int part = 0, scale = 1;
  for (int a = 0; a < 3; ++a, scale *= 3) {
    const std::int64_t u = coordinate(local, a);
    part += scale * (u == 0 ? 0 : u == std::int64_t{block.trees[a]} * P8EST_ROOT_LEN ? 2 : 1);
  }
  return part;
}

// Whether a lattice point may have lattice points in other blocks: it is on
// a part of its block's box that another block shares.
bool on_shared_part(const Layout& L, const Lattice& p) {
  const auto [b, local] = block_point(L, p);
  const int part = box_part(L.blocks[b], local);
  return part != 13 && L.shared[b][part];
}

// The lowest of a point's lattice points: from a tree of its block that
// holds it, every tree reached through p4est's face, edge and corner
// transforms of the point (each to the trees across that the others do not
// reach), then from each of those, until no new one.
Lattice search_canonical(const Layout& L, const Lattice& p) {
  const auto [b, local] = block_point(L, p);
  const Block& block = L.blocks[b];
  std::array<int, 3> brick;
  std::array<p4est_qcoord_t, 3> q;
  for (int a = 0; a < 3; ++a) {
    const std::int64_t u = coordinate(local, a);
    brick[a] = static_cast<int>(std::min<std::int64_t>(u / P8EST_ROOT_LEN, block.trees[a] - 1));
    q[a] = static_cast<p4est_qcoord_t>(u - std::int64_t{brick[a]} * P8EST_ROOT_LEN);
  }
  struct TreePoint {
    p4est_topidx_t tree;
    std::array<p4est_qcoord_t, 3> q;
  };
  std::vector<TreePoint> found = {
      {L.tree_at[b][static_cast<std::size_t>(brick[0] + block.trees[0] *
                                             (brick[1] + block.trees[1] * brick[2]))],
       q}};
  const auto visit = [&](p4est_topidx_t tree, const p4est_qcoord_t* xyz) {
    const std::array<p4est_qcoord_t, 3> at = {xyz[0], xyz[1], xyz[2]};
    for (const TreePoint& f : found) {
      if (f.tree == tree && f.q == at) return;
    }
    found.push_back({tree, at});
  };
  p8est_edge_info_t ei;
  sc_array_init(&ei.edge_transforms, sizeof(p8est_edge_transform_t));
  p8est_corner_info_t ci;
  sc_array_init(&ci.corner_transforms, sizeof(p8est_corner_transform_t));
  Lattice lowest = p;
  for (std::size_t n = 0; n < found.size(); ++n) {
    const TreePoint at = found[n];
    lowest = std::min(lowest, tree_lattice(L, at.tree, at.q.data()));
    // Per axis, the tree's face the point is on: 0 the low one, 1 the high.
    std::array<int, 3> end;
    for (int a = 0; a < 3; ++a) end[a] = at.q[a] == 0 ? 0 : at.q[a] == P8EST_ROOT_LEN ? 1 : -1;
    p4est_qcoord_t out[3];
    for (int a = 0; a < 3; ++a) {
      if (end[a] < 0) continue;
      int transform[9];
      const p4est_topidx_t t =
          p8est_find_face_transform(L.conn, at.tree, 2 * a + end[a], transform);
      if (t < 0) continue;
      p8est_coordinates_transform_face(at.q.data(), out, transform);
      visit(t, out);
    }
    // p4est's edge e along axis e / 4, at the ends (e & 1, e >> 1 & 1) of
    // the other two axes in order.
    for (int a = 0; a < 3; ++a) {
      const int a1 = a == 0 ? 1 : 0, a2 = a == 2 ? 1 : 2;
      if (end[a1] < 0 || end[a2] < 0) continue;
      p8est_find_edge_transform(L.conn, at.tree, 4 * a + end[a1] + 2 * end[a2], &ei);
      for (std::size_t i = 0; i < ei.edge_transforms.elem_count; ++i) {
        const auto* et =
            static_cast<const p8est_edge_transform_t*>(sc_array_index(&ei.edge_transforms, i));
        p8est_coordinates_transform_edge(at.q.data(), out, &ei, et);
        visit(et->ntree, out);
      }
    }
    if (end[0] >= 0 && end[1] >= 0 && end[2] >= 0) {
      p8est_find_corner_transform(L.conn, at.tree, end[0] + 2 * end[1] + 4 * end[2], &ci);
      for (std::size_t i = 0; i < ci.corner_transforms.elem_count; ++i) {
        const auto* ct = static_cast<const p8est_corner_transform_t*>(
            sc_array_index(&ci.corner_transforms, i));
        p8est_coordinates_transform_corner(out, ct->ncorner);
        visit(ct->ntree, out);
      }
    }
  }
  sc_array_reset(&ei.edge_transforms);
  sc_array_reset(&ci.corner_transforms);
  return lowest;
}

Lattice canonical_of(const Layout& L, const Lattice& p) {
  return on_shared_part(L, p) ? search_canonical(L, p) : p;
}

// The position of a lattice point (a canonical one: its block's, the lowest
// that has it): on spec's box (a one-block forest), mesh::structured_position
// at its coordinates in base cells; else by its block's position, or at
// those coordinates.
mesh::Vec3 lattice_position(const Layout& L, const mesh::StructuredMeshSpec* spec,
                            const Lattice& p) {
  constexpr double kRoot = P8EST_ROOT_LEN;
  const auto [b, local] = block_point(L, p);
  // Exact: the coordinates are integers below 2^53, kRoot a power of 2.
  const mesh::Vec3 u = {static_cast<double>(local.x) / kRoot,
                        static_cast<double>(local.y) / kRoot,
                        static_cast<double>(local.z) / kRoot};
  if (spec != nullptr) return mesh::structured_position(*spec, u[0], u[1], u[2]);
  const Block& block = L.blocks[b];
  return block.position ? block.position(u) : u;
}

// What Forest::refine passes its refine callback, through user_pointer.
struct RefineByPosition {
  const Layout* layout;
  const mesh::StructuredMeshSpec* spec;
  const std::function<int(const mesh::Vec3&)>* level_at;
};

int refine_by_position(p8est_t* p8est, p4est_topidx_t which_tree, p8est_quadrant_t* quadrant) {
  const auto* target = static_cast<const RefineByPosition*>(p8est->user_pointer);
  const p4est_qcoord_t half = P8EST_QUADRANT_LEN(quadrant->level) / 2;
  const p4est_qcoord_t center[3] = {quadrant->x + half, quadrant->y + half, quadrant->z + half};
  const Lattice at = tree_lattice(*target->layout, which_tree, center);
  const int level =
      std::min((*target->level_at)(lattice_position(*target->layout, target->spec, at)),
               static_cast<int>(P8EST_QMAXLEVEL));
  return quadrant->level < level;
}


// A leaf, as Forest::adapt finds it before and after: its tree, level and
// first corner within the tree.
struct LeafKey {
  p4est_topidx_t tree;
  int level;
  p4est_qcoord_t x, y, z;
  bool operator==(const LeafKey& o) const {
    return tree == o.tree && level == o.level && x == o.x && y == o.y && z == o.z;
  }
};

struct LeafKeyHash {
  std::size_t operator()(const LeafKey& k) const {
    std::uint64_t h = static_cast<std::uint64_t>(k.tree) * 0x9E3779B97F4A7C15ULL;
    h ^= static_cast<std::uint64_t>(k.level) + 0x7F4A7C15ULL + (h << 6) + (h >> 2);
    h ^= static_cast<std::uint64_t>(k.x) * 0xC2B2AE3D27D4EB4FULL + (h << 6) + (h >> 2);
    h ^= static_cast<std::uint64_t>(k.y) * 0x165667B19E3779F9ULL + (h << 6) + (h >> 2);
    h ^= static_cast<std::uint64_t>(k.z) * 0x27D4EB2F165667C5ULL + (h << 6) + (h >> 2);
    return static_cast<std::size_t>(h);
  }
};

LeafKey leaf_key(p4est_topidx_t tree, const p8est_quadrant_t* q) {
  return {tree, q->level, q->x, q->y, q->z};
}

// The leaves before an adapt, each with its index and flag, through
// user_pointer.
struct OldLeaf {
  mesh::Index index;
  int flag;
};
using OldLeaves = std::unordered_map<LeafKey, OldLeaf, LeafKeyHash>;

int refine_flagged(p8est_t* p8est, p4est_topidx_t which_tree, p8est_quadrant_t* quadrant) {
  const auto* old = static_cast<const OldLeaves*>(p8est->user_pointer);
  const auto it = old->find(leaf_key(which_tree, quadrant));
  return it != old->end() && it->second.flag > 0;
}

// A family whose 8 members were all leaves before, each asking to coarsen
// (not the children of a leaf just refined).
int coarsen_flagged(p8est_t* p8est, p4est_topidx_t which_tree, p8est_quadrant_t* quadrants[]) {
  const auto* old = static_cast<const OldLeaves*>(p8est->user_pointer);
  for (int k = 0; k < P8EST_CHILDREN; ++k) {
    if (quadrants[k] == nullptr) return 0;
    const auto it = old->find(leaf_key(which_tree, quadrants[k]));
    if (it == old->end() || it->second.flag >= 0) return 0;
  }
  return 1;
}

// The ghost layer of Forest::mesh, destroyed with its scope.
struct GhostLayer {
  p8est_ghost_t* ghost = nullptr;
  GhostLayer() = default;
  GhostLayer(const GhostLayer&) = delete;
  GhostLayer& operator=(const GhostLayer&) = delete;
  ~GhostLayer() {
    if (ghost != nullptr) p8est_ghost_destroy(ghost);
  }
};

// What a cell's owner tells the ranks that hold it as a ghost, so that they
// build it as it does (Forest::mesh): bit e (0..11) if the midpoint of its
// edge e (p4est's order) is a node, bit kCenterBit + l if the center of its
// side l is, and bit kCoarserBit + l if the leaf across side l is coarser.
using CellShape = std::uint32_t;
constexpr int kCenterBit = 12;
constexpr int kCoarserBit = 18;

// A leaf of the brick by its first corner and level.
struct LeafPlace {
  Lattice origin;
  int level;
  bool operator==(const LeafPlace& o) const { return origin == o.origin && level == o.level; }
};
struct LeafPlaceHash {
  std::size_t operator()(const LeafPlace& p) const {
    return LatticeHash{}(p.origin) ^ (static_cast<std::size_t>(p.level) * 0x9E3779B97F4A7C15ULL);
  }
};

Lattice shifted(Lattice p, int axis, std::int64_t delta) {
  (axis == 0 ? p.x : axis == 1 ? p.y : p.z) += delta;
  return p;
}

// The 8 corners of the octant at origin with edge len, in p4est's order
// (corner k at offset (k & 1, (k >> 1) & 1, k >> 2)).
std::array<Lattice, P8EST_CHILDREN> octant_at(const Lattice& origin, std::int64_t len) {
  std::array<Lattice, P8EST_CHILDREN> octant;
  for (int k = 0; k < P8EST_CHILDREN; ++k) {
    octant[k] = {origin.x + (k & 1) * len, origin.y + ((k >> 1) & 1) * len,
                 origin.z + (k >> 2) * len};
  }
  return octant;
}

// A face's center (the midpoint of its lowest and highest corners, a lattice
// point: a face is a leaf's side, or a quarter of one against four finer
// leaves, its edges 2 lattice units at least), in the lattice of the
// block of the cell whose points these are. Its canonical point finds the
// face from either of its cells: no two faces share a center, which is
// inside each.
Lattice face_center(const std::vector<Lattice>& points) {
  Lattice lo = points[0], hi = points[0];
  for (const Lattice& p : points) {
    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
  }
  return midpoint(lo, hi);
}

// The cell faces of an octant's side l, outward, as Forest::mesh builds
// them: emit(points) for each. A side whose center is a node (node_of(p) >=
// 0) is against four finer leaves and is four quads, one per corner of the
// side, in the side's corner order (corner, edge midpoint, face center, edge
// midpoint); otherwise one polygon, its corners with the edge midpoints that
// are nodes between them.
template <class NodeOf, class Emit>
void side_polygons(const std::array<Lattice, P8EST_CHILDREN>& octant, int l,
                   const NodeOf& node_of, const Emit& emit) {
  std::array<Lattice, 4> q;
  for (int i = 0; i < 4; ++i) q[i] = octant[kOctantFaceCorners[l][i]];
  const Lattice center = midpoint(q[0], q[2]);
  std::vector<Lattice> polygon;
  polygon.reserve(8);
  if (node_of(center) >= 0) {
    for (int i = 0; i < 4; ++i) {
      polygon = {q[i], midpoint(q[i], q[(i + 1) % 4]), center, midpoint(q[(i + 3) % 4], q[i])};
      emit(polygon);
    }
    return;
  }
  for (int i = 0; i < 4; ++i) {
    polygon.push_back(q[i]);
    const Lattice mid = midpoint(q[i], q[(i + 1) % 4]);
    if (node_of(mid) >= 0) polygon.push_back(mid);
  }
  emit(polygon);
}

// A tree vertex on a block's box, by what names it in every block that has
// it: a corner by its name {0, name}; a point of an edge by its ends' names,
// the lower first, and its distance in trees from that end {1, lo, hi, t};
// a point inside a side by the side's names from its lowest, n0, along the
// side to its lower neighbor n1, then the other n2 and the opposite n3, and
// its distances in trees along those {2, n0, n1, n2, n3, s, t}.
using VertexKey = std::array<std::int64_t, 7>;

// The blocks' layout: each block's trees along its brick's space-filling
// curve (p8est_connectivity_new_brick), block after block; a vertex per
// point of each block's tree lattice, one per name on the blocks' boxes
// (VertexKey); p4est's connectivity of those (p8est_connectivity_complete);
// and the parts of each block's box other blocks have every corner name of.
// Checks the blocks (Forest's constructor) and that p4est's transforms take
// each tree vertex on a shared part to the same vertices as the names.
std::shared_ptr<const Layout> make_layout(std::vector<Block> blocks) {
  if (blocks.empty()) throw std::invalid_argument("Forest: no block");
  auto L = std::make_shared<Layout>();
  const auto nb = static_cast<int>(blocks.size());
  for (int b = 0; b < nb; ++b) {
    const Block& block = blocks[b];
    const std::string which = "Forest: block " + std::to_string(b);
    for (const int n : block.trees) {
      if (n < 1) throw std::invalid_argument(which + " has fewer than 1 tree along an axis");
    }
    const std::set<std::int64_t> names(block.corners.begin(), block.corners.end());
    if (names.size() != 8) throw std::invalid_argument(which + " has two corners of one name");
    for (const int tag : block.side_tag) {
      if (tag < 0 || tag >= mesh::kNumSides) {
        throw std::invalid_argument(which + " has a side tag outside [0, 6)");
      }
    }
  }
  // A side two blocks share: each one's names around it, outward (the
  // right-hand rule, kOctantFaceCorners), are the other's backwards, as two
  // blocks on either side of a side have them; the same way round is a
  // mirror image, which no rotation glues.
  std::map<std::array<std::int64_t, 4>, std::pair<int, std::array<std::int64_t, 4>>> sides;
  for (int b = 0; b < nb; ++b) {
    for (int l = 0; l < P8EST_FACES; ++l) {
      std::array<std::int64_t, 4> around, set;
      for (int i = 0; i < 4; ++i) around[i] = blocks[b].corners[kOctantFaceCorners[l][i]];
      set = around;
      std::sort(set.begin(), set.end());
      const auto [it, created] = sides.emplace(set, std::make_pair(b, around));
      if (created) continue;
      if (it->second.first < 0) throw std::invalid_argument("Forest: three blocks share a side");
      const std::array<std::int64_t, 4>& other = it->second.second;
      bool backwards = false;
      for (int shift = 0; shift < 4 && !backwards; ++shift) {
        backwards = true;
        for (int i = 0; i < 4; ++i) backwards = backwards && around[i] == other[(shift + 4 - i) % 4];
      }
      if (!backwards) {
        throw std::invalid_argument("Forest: blocks " + std::to_string(it->second.first) + " and " +
                                    std::to_string(b) +
                                    " share a side as mirror images (no rotation glues them)");
      }
      it->second.first = -1;
    }
  }
  L->blocks = std::move(blocks);

  // The lattices side by side, the trees block by block.
  std::int64_t x0 = 0;
  p4est_topidx_t trees = 0;
  L->tree_at.resize(nb);
  for (int b = 0; b < nb; ++b) {
    const std::array<int, 3>& n = L->blocks[b].trees;
    L->block_x0.push_back(x0);
    x0 += (std::int64_t{n[0]} + 1) * P8EST_ROOT_LEN;
    // A brick's vertices sit at integer coordinates; a tree's first corner
    // is its brick position.
    p8est_connectivity_t* brick = p8est_connectivity_new_brick(n[0], n[1], n[2], 0, 0, 0);
    L->tree_at[b].assign(static_cast<std::size_t>(brick->num_trees), -1);
    for (p4est_topidx_t t = 0; t < brick->num_trees; ++t) {
      const double* v = brick->vertices + 3 * brick->tree_to_vertex[P8EST_CHILDREN * t];
      const auto i = static_cast<int>(std::lround(v[0]));
      const auto j = static_cast<int>(std::lround(v[1]));
      const auto k = static_cast<int>(std::lround(v[2]));
      L->tree_at[b][static_cast<std::size_t>(i + n[0] * (j + n[1] * k))] = trees + t;
      L->tree_block.push_back(b);
      L->tree_brick.push_back({i, j, k});
    }
    trees += brick->num_trees;
    p8est_connectivity_destroy(brick);
  }

  // The vertices: each block's tree lattice, a point on its box named by
  // VertexKey, its sides' and edges' tree counts the same in every block
  // that has them.
  std::map<VertexKey, p4est_topidx_t> named;
  std::map<std::array<std::int64_t, 2>, int> edge_trees;
  std::map<std::array<std::int64_t, 4>, std::array<int, 2>> side_trees;
  std::vector<double> coordinates;
  std::vector<std::vector<p4est_topidx_t>> vertex(nb);
  const auto conformal = [](auto& counts, const auto& key, const auto& n, const char* what) {
    const auto [it, created] = counts.emplace(key, n);
    if (!created && it->second != n) {
      throw std::invalid_argument(std::string("Forest: blocks glued along ") + what +
                                  " with different trees there");
    }
  };
  for (int b = 0; b < nb; ++b) {
    const Block& block = L->blocks[b];
    const std::array<int, 3>& n = block.trees;
    vertex[b].resize(static_cast<std::size_t>(n[0] + 1) * (n[1] + 1) * (n[2] + 1));
    std::array<int, 3> at;
    for (at[2] = 0; at[2] <= n[2]; ++at[2]) {
      for (at[1] = 0; at[1] <= n[1]; ++at[1]) {
        for (at[0] = 0; at[0] <= n[0]; ++at[0]) {
          // The free axes (inside the box along them) and the corner bits of
          // the others.
          std::vector<int> free;
          int bits = 0;
          for (int a = 0; a < 3; ++a) {
            if (at[a] == n[a]) bits |= 1 << a;
            if (at[a] > 0 && at[a] < n[a]) free.push_back(a);
          }
          const auto name = [&](int corner) { return block.corners[corner]; };
          std::optional<VertexKey> key;
          if (free.empty()) {
            key = VertexKey{0, name(bits)};
          } else if (free.size() == 1) {
            const int a = free[0];
            const std::int64_t lo = name(bits), hi = name(bits | 1 << a);
            conformal(edge_trees, std::array<std::int64_t, 2>{std::min(lo, hi), std::max(lo, hi)},
                      n[a], "an edge");
            key = lo < hi ? VertexKey{1, lo, hi, at[a]} : VertexKey{1, hi, lo, n[a] - at[a]};
          } else if (free.size() == 2) {
            // The side's corners (s, t) at (0, 0), (1, 0), (0, 1), (1, 1)
            // along its free axes u < v, from the lowest name.
            const int u = free[0], v = free[1];
            std::array<std::array<std::int64_t, 2>, 2> c;
            int s0 = 0, t0 = 0;
            for (int s = 0; s < 2; ++s) {
              for (int t = 0; t < 2; ++t) {
                c[s][t] = name(bits | s << u | t << v);
                if (c[s][t] < c[s0][t0]) s0 = s, t0 = t;
              }
            }
            const std::int64_t ds = s0 == 0 ? at[u] : n[u] - at[u];
            const std::int64_t dt = t0 == 0 ? at[v] : n[v] - at[v];
            const std::int64_t along_u = c[1 - s0][t0], along_v = c[s0][1 - t0];
            const std::int64_t opposite = c[1 - s0][1 - t0];
            const bool u_first = along_u < along_v;
            const std::array<std::int64_t, 4> side = {c[s0][t0], u_first ? along_u : along_v,
                                                      u_first ? along_v : along_u, opposite};
            conformal(side_trees, side,
                      u_first ? std::array<int, 2>{n[u], n[v]} : std::array<int, 2>{n[v], n[u]},
                      "a side");
            key = VertexKey{2, side[0], side[1], side[2], side[3], u_first ? ds : dt,
                            u_first ? dt : ds};
          }
          auto& id =
              vertex[b][static_cast<std::size_t>(at[0] + (n[0] + 1) * (at[1] + (n[1] + 1) * at[2]))];
          id = static_cast<p4est_topidx_t>(coordinates.size() / 3);
          if (key) {
            const auto [it, created] = named.emplace(*key, id);
            id = it->second;
            if (!created) continue;
          }
          // A new vertex at its lattice point, in trees.
          coordinates.insert(coordinates.end(),
                             {static_cast<double>(L->block_x0[b] / P8EST_ROOT_LEN + at[0]),
                              static_cast<double>(at[1]), static_cast<double>(at[2])});
        }
      }
    }
  }

  const auto vertices = static_cast<p4est_topidx_t>(coordinates.size() / 3);
  L->conn = p8est_connectivity_new(vertices, trees, 0, 0, 0, 0);
  std::copy(coordinates.begin(), coordinates.end(), L->conn->vertices);
  for (p4est_topidx_t t = 0; t < trees; ++t) {
    const int b = L->tree_block[t];
    const std::array<int, 3>& n = L->blocks[b].trees;
    const std::array<int, 3>& brick = L->tree_brick[t];
    for (int k = 0; k < P8EST_CHILDREN; ++k) {
      const int i = brick[0] + (k & 1), j = brick[1] + ((k >> 1) & 1), l = brick[2] + (k >> 2);
      L->conn->tree_to_vertex[P8EST_CHILDREN * t + k] =
          vertex[b][static_cast<std::size_t>(i + (n[0] + 1) * (j + (n[1] + 1) * l))];
    }
    for (int f = 0; f < P8EST_FACES; ++f) {
      L->conn->tree_to_tree[P8EST_FACES * t + f] = t;
      L->conn->tree_to_face[P8EST_FACES * t + f] = static_cast<std::int8_t>(f);
    }
  }
  // (p8est_connectivity_is_valid is not called: it costs ~n^2 on a brick of
  // n trees, 1.3 s at 30^3, where the checks below are linear.)
  p8est_connectivity_complete(L->conn);

  // The parts of each box another block has every corner name of.
  L->shared.assign(nb, {});
  for (int b = 0; b < nb; ++b) {
    for (int part = 0; part < 27; ++part) {
      if (part == 13) continue;
      std::vector<std::int64_t> names;
      for (int k = 0; k < P8EST_CHILDREN; ++k) {
        bool on = true;
        for (int a = 0, scale = 1; a < 3; ++a, scale *= 3) {
          const int s = part / scale % 3;
          on = on && (s == 1 || s == 2 * ((k >> a) & 1));
        }
        if (on) names.push_back(L->blocks[b].corners[k]);
      }
      for (int other = 0; other < nb && !L->shared[b][part]; ++other) {
        if (other == b) continue;
        const auto& c = L->blocks[other].corners;
        L->shared[b][part] = std::all_of(names.begin(), names.end(), [&](std::int64_t x) {
          return std::find(c.begin(), c.end(), x) != c.end();
        });
      }
      L->any_shared = L->any_shared || L->shared[b][part];
    }
  }

  // p4est's gluing is the names': each tree vertex on a shared part has one
  // canonical lattice point, shared by no other vertex.
  std::unordered_map<p4est_topidx_t, Lattice> point_of;
  std::unordered_map<Lattice, p4est_topidx_t, LatticeHash> vertex_at;
  for (int b = 0; b < nb && L->any_shared; ++b) {
    const std::array<int, 3>& n = L->blocks[b].trees;
    for (int k = 0; k <= n[2]; ++k) {
      for (int j = 0; j <= n[1]; ++j) {
        for (int i = 0; i <= n[0]; ++i) {
          const Lattice p = {L->block_x0[b] + std::int64_t{i} * P8EST_ROOT_LEN,
                             std::int64_t{j} * P8EST_ROOT_LEN, std::int64_t{k} * P8EST_ROOT_LEN};
          if (!on_shared_part(*L, p)) continue;
          const p4est_topidx_t id =
              vertex[b][static_cast<std::size_t>(i + (n[0] + 1) * (j + (n[1] + 1) * k))];
          const Lattice c = search_canonical(*L, p);
          const auto [at, new_vertex] = point_of.emplace(id, c);
          const auto [owner, new_point] = vertex_at.emplace(c, id);
          if (!(at->second == c) || owner->second != id) {
            throw std::invalid_argument(
                "Forest: p4est's connectivity does not join the blocks as their corner names "
                "do (a gluing no rotation makes?)");
          }
        }
      }
    }
  }
  return L;
}

}  // namespace

Forest::Forest(int nx, int ny, int nz, Ranks ranks)
    : Forest(std::vector<Block>{Block{{nx, ny, nz}}}, ranks) {}

Forest::Forest(std::vector<Block> blocks, Ranks ranks) {
  init_p4est_once();
  layout_ = make_layout(std::move(blocks));
  p8est_ = p8est_new(ranks == Ranks::All ? sc_MPI_COMM_WORLD : sc_MPI_COMM_SELF, layout_->conn,
                     0, nullptr, nullptr);
}

Forest::~Forest() {
  // The forest before the connectivity it borrows (layout_, a member,
  // outlives this body).
  if (p8est_ != nullptr) p8est_destroy(p8est_);
}

Forest::Forest(const Forest& other)
    : layout_(other.layout_), p8est_(p8est_copy(other.p8est_, 0)) {}

Forest::Forest(Forest&& other) noexcept : layout_(std::move(other.layout_)), p8est_(other.p8est_) {
  other.p8est_ = nullptr;
}

Forest& Forest::operator=(Forest other) {
  std::swap(layout_, other.layout_);
  std::swap(p8est_, other.p8est_);
  return *this;
}

int Forest::num_blocks() const { return static_cast<int>(layout_->blocks.size()); }

std::int64_t Forest::num_trees() const { return layout_->conn->num_trees; }

std::int64_t Forest::num_leaves() const { return p8est_->global_num_quadrants; }

std::vector<std::int64_t> Forest::leaves_per_level() const {
  std::vector<std::int64_t> counts;
  p8est_iterate(p8est_, nullptr, &counts, count_volume, nullptr, nullptr, nullptr);
  if (p8est_->mpisize == 1) return counts;
  counts.resize(static_cast<std::size_t>(sync::global_max(static_cast<long>(counts.size()))), 0);
  for (std::int64_t& n : counts) n = sync::global_sum(static_cast<long>(n));
  return counts;
}

std::int64_t Forest::num_local_leaves() const { return p8est_->local_num_quadrants; }

void Forest::partition() {
  if (p8est_->mpisize > 1) p8est_partition(p8est_, 1, nullptr);
}

std::vector<std::vector<unsigned char>> Forest::partition(
    const std::vector<std::vector<unsigned char>>& data) {
  if (static_cast<std::int64_t>(data.size()) != p8est_->local_num_quadrants) {
    throw std::invalid_argument("Forest::partition: not one datum per leaf");
  }
  if (p8est_->mpisize == 1) return data;
  const std::vector<p4est_gloidx_t> before(p8est_->global_first_quadrant,
                                           p8est_->global_first_quadrant + p8est_->mpisize + 1);
  p8est_partition(p8est_, 1, nullptr);
  const p4est_gloidx_t* after = p8est_->global_first_quadrant;
  // p4est's messages, on their own tags.
  constexpr int kSizeTag = 4041, kDataTag = 4042;
  std::vector<int> sizes(data.size());
  std::vector<unsigned char> out;
  for (std::size_t i = 0; i < data.size(); ++i) {
    sizes[i] = static_cast<int>(data[i].size());
    out.insert(out.end(), data[i].begin(), data[i].end());
  }
  std::vector<int> new_sizes(static_cast<std::size_t>(p8est_->local_num_quadrants));
  p8est_transfer_fixed(after, before.data(), p8est_->mpicomm, kSizeTag, new_sizes.data(),
                       sizes.data(), sizeof(int));
  std::size_t total = 0;
  for (const int n : new_sizes) total += static_cast<std::size_t>(n);
  std::vector<unsigned char> in(total);
  p8est_transfer_custom(after, before.data(), p8est_->mpicomm, kDataTag, in.data(),
                        new_sizes.data(), out.data(), sizes.data());
  std::vector<std::vector<unsigned char>> result(new_sizes.size());
  std::size_t at = 0;
  for (std::size_t i = 0; i < new_sizes.size(); ++i) {
    result[i].assign(in.begin() + static_cast<std::ptrdiff_t>(at),
                     in.begin() + static_cast<std::ptrdiff_t>(at + new_sizes[i]));
    at += static_cast<std::size_t>(new_sizes[i]);
  }
  return result;
}

std::int64_t Forest::tree_at(int i, int j, int k) const { return tree_at(0, i, j, k); }

std::int64_t Forest::tree_at(int block, int i, int j, int k) const {
  if (block < 0 || block >= num_blocks()) throw std::out_of_range("Forest::tree_at: no such block");
  const std::array<int, 3>& n = layout_->blocks[block].trees;
  if (i < 0 || i >= n[0] || j < 0 || j >= n[1] || k < 0 || k >= n[2]) {
    throw std::out_of_range("Forest::tree_at: outside the block");
  }
  return layout_->tree_at[block][static_cast<std::size_t>(i + n[0] * (j + n[1] * k))];
}

std::int64_t Forest::block_origin(int block) const {
  if (block < 0 || block >= num_blocks()) {
    throw std::out_of_range("Forest::block_origin: no such block");
  }
  return layout_->block_x0[block];
}

LatticePoint Forest::canonical(const LatticePoint& p) const {
  const Lattice c = canonical_of(*layout_, {p[0], p[1], p[2]});
  return {c.x, c.y, c.z};
}

void Forest::refine_tree(std::int64_t tree, int level) {
  if (tree < 0 || tree >= num_trees()) {
    throw std::out_of_range("Forest::refine_tree: no such tree");
  }
  if (level < 0 || level > P8EST_QMAXLEVEL) {
    throw std::out_of_range("Forest::refine_tree: level out of range");
  }
  RefineTarget target{static_cast<p4est_topidx_t>(tree), level};
  p8est_->user_pointer = &target;
  p8est_refine(p8est_, 1, refine_in_tree, nullptr);
  p8est_->user_pointer = nullptr;
}

void Forest::refine_trees(const std::vector<int>& level) {
  if (static_cast<std::int64_t>(level.size()) != num_trees()) {
    throw std::invalid_argument("Forest::refine_trees: not one level per tree");
  }
  for (const int l : level) {
    if (l < 0 || l > P8EST_QMAXLEVEL) {
      throw std::out_of_range("Forest::refine_trees: level out of range");
    }
  }
  p8est_->user_pointer = const_cast<std::vector<int>*>(&level);
  p8est_refine(p8est_, 1, refine_to_tree_level, nullptr);
  p8est_->user_pointer = nullptr;
}

namespace {

// Throws std::invalid_argument, from caller, unless spec is valid and the
// forest one block of spec's trees.
void check_one_block(const Forest::Layout& L, const mesh::StructuredMeshSpec& spec,
                     const std::string& caller) {
  mesh::check_structured_spec(spec);
  const std::array<int, 3>& n = L.blocks[0].trees;
  if (L.blocks.size() != 1 || spec.nx != n[0] || spec.ny != n[1] || spec.nz != n[2]) {
    throw std::invalid_argument(caller + ": the mesh's cell counts are not the brick's");
  }
}

}  // namespace

void Forest::refine(const mesh::StructuredMeshSpec& spec,
                    const std::function<int(const mesh::Vec3&)>& level_at) {
  check_one_block(*layout_, spec, "Forest::refine");
  refine_at(&spec, level_at);
}

void Forest::refine(const std::function<int(const mesh::Vec3&)>& level_at) {
  refine_at(nullptr, level_at);
}

void Forest::refine_at(const mesh::StructuredMeshSpec* spec,
                       const std::function<int(const mesh::Vec3&)>& level_at) {
  RefineByPosition target{layout_.get(), spec, &level_at};
  p8est_->user_pointer = &target;
  p8est_refine(p8est_, 1, refine_by_position, nullptr);
  p8est_->user_pointer = nullptr;
}

void Forest::balance() { p8est_balance(p8est_, P8EST_CONNECT_FULL, nullptr); }

std::vector<Ancestry> Forest::adapt(const std::vector<int>& flag) {
  if (static_cast<std::int64_t>(flag.size()) != p8est_->local_num_quadrants) {
    throw std::invalid_argument("Forest::adapt: not one flag per leaf");
  }
  if (!is_balanced()) throw std::invalid_argument("Forest::adapt: the forest is not 2:1 balanced");
  OldLeaves old;
  old.reserve(flag.size());
  mesh::Index index = 0;
  for (p4est_topidx_t t = p8est_->first_local_tree; t <= p8est_->last_local_tree; ++t) {
    p8est_tree_t* tree = p8est_tree_array_index(p8est_->trees, t);
    for (std::size_t q = 0; q < tree->quadrants.elem_count; ++q, ++index) {
      const p8est_quadrant_t* quad = p8est_quadrant_array_index(&tree->quadrants, q);
      const int f = flag[index];
      if (f < -1 || f > 1) throw std::invalid_argument("Forest::adapt: a flag not in {-1, 0, 1}");
      if (f > 0 && quad->level >= P8EST_QMAXLEVEL) {
        throw std::invalid_argument("Forest::adapt: a leaf at the deepest level flagged to refine");
      }
      old.emplace(leaf_key(t, quad), OldLeaf{index, f});
    }
  }
  p8est_->user_pointer = &old;
  p8est_refine(p8est_, 0, refine_flagged, nullptr);
  p8est_coarsen(p8est_, 0, coarsen_flagged, nullptr);
  p8est_->user_pointer = nullptr;
  balance();

  std::vector<Ancestry> ancestry;
  ancestry.reserve(static_cast<std::size_t>(p8est_->local_num_quadrants));
  for (p4est_topidx_t t = p8est_->first_local_tree; t <= p8est_->last_local_tree; ++t) {
    p8est_tree_t* tree = p8est_tree_array_index(p8est_->trees, t);
    for (std::size_t q = 0; q < tree->quadrants.elem_count; ++q) {
      const p8est_quadrant_t* quad = p8est_quadrant_array_index(&tree->quadrants, q);
      Ancestry a;
      auto it = old.find(leaf_key(t, quad));
      if (it == old.end() && quad->level > 0) {
        p8est_quadrant_t parent;
        p8est_quadrant_parent(quad, &parent);
        it = old.find(leaf_key(t, &parent));
        if (it != old.end()) {
          a.fate = Fate::Refined;
          a.child = p8est_quadrant_child_id(quad);
        }
      } else if (it != old.end()) {
        a.fate = Fate::Kept;
      }
      if (it != old.end()) {
        a.old[0] = it->second.index;
      } else {
        p8est_quadrant_t children[P8EST_CHILDREN];
        p8est_quadrant_childrenv(quad, children);
        a.fate = Fate::Coarsened;
        for (int k = 0; k < P8EST_CHILDREN; ++k) {
          const auto it = old.find(leaf_key(t, &children[k]));
          if (it == old.end()) {
            throw std::logic_error("Forest::adapt: a new leaf with no old leaf, parent or children");
          }
          a.old[k] = it->second.index;
        }
      }
      ancestry.push_back(a);
    }
  }
  return ancestry;
}

bool Forest::is_balanced() const {
  return p8est_is_balanced(p8est_, P8EST_CONNECT_FULL) != 0;
}

FaceCounts Forest::count_faces() const {
  FaceCounts counts;
  p8est_iterate(p8est_, nullptr, &counts, nullptr, count_face, nullptr, nullptr);
  return counts;
}

ForestMesh Forest::mesh(const mesh::StructuredMeshSpec& spec) const {
  check_one_block(*layout_, spec, "Forest::mesh");
  if (spec.mapping == mesh::MeshMapping::Polar && spec.x_min == 0.0) {
    throw std::invalid_argument(
        "Forest::mesh: a polar mesh down to r = 0 has an axis; the forest cannot merge its "
        "nodes (use the structured producer)");
  }
  return build_mesh(&spec);
}

ForestMesh Forest::mesh() const { return build_mesh(nullptr); }

ForestMesh Forest::build_mesh(const mesh::StructuredMeshSpec* spec) const {
  using mesh::Index;
  const Layout& L = *layout_;
  if (!is_balanced()) {
    throw std::invalid_argument("Forest::mesh: the forest is not 2:1 balanced");
  }
  // Points on the parts of the blocks' boxes they share are searched for
  // once (canonical_of); every point is an octant's, in its block.
  std::unordered_map<Lattice, Lattice, LatticeHash> searched;
  const auto key = [&](const Lattice& p) {
    if (!L.any_shared || !on_shared_part(L, p)) return p;
    const auto it = searched.find(p);
    if (it != searched.end()) return it->second;
    return searched.emplace(p, search_canonical(L, p)).first->second;
  };
  // The octant level with leaf (tree, quad) across its side l, in its own
  // tree's coordinates, and that tree's side it meets this one by; none on
  // the boundary.
  struct Across {
    p4est_topidx_t tree;
    p8est_quadrant_t quad;
    int side;
  };
  const auto across_of = [&](p4est_topidx_t tree, const p8est_quadrant_t& quad,
                             int l) -> std::optional<Across> {
    Across a;
    int nface = 0;
    a.tree = static_cast<p4est_topidx_t>(
        p8est_quadrant_face_neighbor_extra(&quad, tree, l, &a.quad, &nface, L.conn));
    if (a.tree < 0) return std::nullopt;
    a.side = nface % P8EST_FACES;
    return a;
  };
  const int me = p8est_->mpirank;
  const int ranks = p8est_->mpisize;
  GhostLayer layer;
  if (ranks > 1) layer.ghost = p8est_ghost_new(p8est_, P8EST_CONNECT_FULL);
  p8est_ghost_t* ghost = layer.ghost;

  // The local leaves in global order: the ghosts of lower ranks, this rank's
  // leaves, the ghosts of higher ranks (p4est keeps its ghosts in global
  // order).
  struct Leaf {
    p4est_topidx_t tree;
    p8est_quadrant_t quad;
    int rank;
    std::int64_t local_num;  // among its rank's leaves
  };
  const std::int64_t owned_count = p8est_->local_num_quadrants;
  const std::size_t ghost_count = ghost ? ghost->ghosts.elem_count : 0;
  const std::int64_t num_cells = owned_count + static_cast<std::int64_t>(ghost_count);
  // The flat face-corner indices, at most 24 faces of 4 nodes per cell, must
  // fit in Index.
  if (num_cells > std::numeric_limits<Index>::max() / (4 * P8EST_FACES * 4)) {
    throw std::invalid_argument("Forest::mesh: too many cells for Index");
  }
  const auto lower = static_cast<Index>(ghost ? ghost->proc_offsets[me] : 0);
  const Index owned_first = lower;
  const auto owned_last = static_cast<Index>(lower + owned_count);
  std::vector<Leaf> leaves;
  leaves.reserve(static_cast<std::size_t>(num_cells));
  int owner = 0;
  const auto add_ghost = [&](std::size_t g) {
    while (static_cast<std::size_t>(ghost->proc_offsets[owner + 1]) <= g) ++owner;
    const p8est_quadrant_t* q = p8est_quadrant_array_index(&ghost->ghosts, g);
    leaves.push_back({q->p.piggy3.which_tree, *q, owner, q->p.piggy3.local_num});
  };
  for (std::size_t g = 0; g < static_cast<std::size_t>(lower); ++g) add_ghost(g);
  std::int64_t local_num = 0;
  for (p4est_topidx_t t = p8est_->first_local_tree; t <= p8est_->last_local_tree; ++t) {
    p8est_tree_t* tree = p8est_tree_array_index(p8est_->trees, t);
    for (std::size_t q = 0; q < tree->quadrants.elem_count; ++q) {
      leaves.push_back({t, *p8est_quadrant_array_index(&tree->quadrants, q), me, local_num++});
    }
  }
  for (std::size_t g = static_cast<std::size_t>(lower); g < ghost_count; ++g) add_ghost(g);

  ForestMesh fm;
  mesh::Mesh& m = fm.mesh;
  fm.cell_origin.reserve(static_cast<std::size_t>(num_cells));
  fm.cell_tree.reserve(static_cast<std::size_t>(num_cells));
  fm.cell_level.reserve(static_cast<std::size_t>(num_cells));
  // Each cell's 8 corners, as lattice points, and the cells by origin and
  // level.
  std::vector<std::array<Lattice, P8EST_CHILDREN>> corners;
  corners.reserve(static_cast<std::size_t>(num_cells));
  std::unordered_map<LeafPlace, Index, LeafPlaceHash> leaf_at;
  leaf_at.reserve(static_cast<std::size_t>(num_cells));
  for (const Leaf& leaf : leaves) {
    const p8est_quadrant_t* quad = &leaf.quad;
    const Lattice first = octant_origin(L, leaf.tree, *quad);
    leaf_at.emplace(LeafPlace{first, quad->level}, static_cast<Index>(corners.size()));
    corners.push_back(octant_at(first, P8EST_QUADRANT_LEN(quad->level)));
    fm.cell_origin.push_back({first.x, first.y, first.z});
    fm.cell_tree.push_back(leaf.tree);
    fm.cell_level.push_back(quad->level);
  }
  m.cell_level = fm.cell_level;
  const auto cells = static_cast<Index>(num_cells);
  // Whether side l of cell c is on its block's box; if not, the leaf across
  // is in its block, at its lattice point shifted by its edge.
  const auto on_box = [&](Index c, int l) {
    const int axis = l / 2;
    const int b = L.tree_block[leaves[c].tree];
    const std::int64_t first = fm.cell_origin[c][axis] - (axis == 0 ? L.block_x0[b] : 0);
    const std::int64_t plane = first + ((l & 1) ? P8EST_QUADRANT_LEN(fm.cell_level[c]) : 0);
    return plane == 0 || plane == std::int64_t{L.blocks[b].trees[axis]} * P8EST_ROOT_LEN;
  };

  // Nodes: every node is a corner of some leaf, numbered as the cells'
  // corners first reach it (with the cell that does); a ghost's hanging node
  // that is no local leaf's corner is added when its cell's nodes are. Found
  // by their canonical lattice points (key).
  std::unordered_map<Lattice, Index, LatticeHash> node_at;
  node_at.reserve(static_cast<std::size_t>(num_cells) * 2);
  std::vector<Index> first_corner_cell;
  const auto add_node = [&](const Lattice& p, Index first_cell) {
    const Index id = m.num_nodes();
    node_at.emplace(p, id);
    fm.node_lattice.push_back({p.x, p.y, p.z});
    fm.node_hanging.push_back(false);
    first_corner_cell.push_back(first_cell);
    const mesh::Vec3 x = lattice_position(L, spec, p);
    m.node_x.push_back(x[0]);
    m.node_y.push_back(x[1]);
    m.node_z.push_back(x[2]);
    return id;
  };
  for (Index c = 0; c < cells; ++c) {
    for (const Lattice& p : corners[c]) {
      const Lattice k = key(p);
      if (node_at.count(k) == 0) add_node(k, c);
    }
  }
  const auto node_of = [&](const Lattice& p) {
    const auto it = node_at.find(key(p));
    return it == node_at.end() ? Index{-1} : it->second;
  };

  // Each cell's shape: this rank's from its leaves and ghosts (every leaf
  // touching one of its cells is local), a ghost's from its owner.
  std::vector<CellShape> shape(static_cast<std::size_t>(num_cells), 0);
  for (Index c = owned_first; c < owned_last; ++c) {
    const auto& octant = corners[c];
    CellShape s = 0;
    for (int e = 0; e < P8EST_EDGES; ++e) {
      const Lattice mid =
          midpoint(octant[p8est_edge_corners[e][0]], octant[p8est_edge_corners[e][1]]);
      if (node_of(mid) >= 0) s |= CellShape{1} << e;
    }
    for (int l = 0; l < P8EST_FACES; ++l) {
      const Lattice center =
          midpoint(octant[kOctantFaceCorners[l][0]], octant[kOctantFaceCorners[l][2]]);
      if (node_of(center) >= 0) {
        s |= CellShape{1} << (kCenterBit + l);
        continue;
      }
      Lattice across;
      if (on_box(c, l)) {
        const std::optional<Across> a = across_of(leaves[c].tree, leaves[c].quad, l);
        if (!a) continue;
        across = octant_origin(L, a->tree, a->quad);
      } else {
        const Lattice origin = {fm.cell_origin[c][0], fm.cell_origin[c][1], fm.cell_origin[c][2]};
        const std::int64_t len = P8EST_QUADRANT_LEN(fm.cell_level[c]);
        across = shifted(origin, l / 2, (l & 1) ? len : -len);
      }
      if (leaf_at.count(LeafPlace{across, fm.cell_level[c]}) == 0) {
        s |= CellShape{1} << (kCoarserBit + l);
      }
    }
    shape[c] = s;
  }
  if (ghost) {
    std::vector<void*> mirror_data(ghost->mirrors.elem_count);
    for (std::size_t i = 0; i < mirror_data.size(); ++i) {
      const p8est_quadrant_t* q = p8est_quadrant_array_index(&ghost->mirrors, i);
      mirror_data[i] = &shape[static_cast<std::size_t>(owned_first + q->p.piggy3.local_num)];
    }
    std::vector<CellShape> ghost_shape(ghost_count);
    p8est_ghost_exchange_custom(p8est_, ghost, sizeof(CellShape), mirror_data.data(),
                                ghost_shape.data());
    for (std::size_t g = 0; g < ghost_count; ++g) {
      const std::size_t c = g < static_cast<std::size_t>(lower) ? g : g + owned_count;
      shape[c] = ghost_shape[g];
    }
  }

  // Each cell's nodes: the corners, then the edge- and face-hanging nodes.
  m.cell_nodes.reserve(static_cast<std::size_t>(num_cells) * P8EST_CHILDREN);
  m.cell_node_offset.reserve(static_cast<std::size_t>(num_cells) + 1);
  for (Index c = 0; c < cells; ++c) {
    const auto& octant = corners[c];
    for (const Lattice& p : octant) m.cell_nodes.push_back(node_at.at(key(p)));
    const auto add_hanging = [&](const Lattice& point) {
      Index p = node_of(point);
      if (p < 0) p = add_node(key(point), -1);
      m.cell_nodes.push_back(p);
      fm.node_hanging[p] = true;
    };
    for (int e = 0; e < P8EST_EDGES; ++e) {
      if (!((shape[c] >> e) & 1)) continue;
      add_hanging(midpoint(octant[p8est_edge_corners[e][0]], octant[p8est_edge_corners[e][1]]));
    }
    for (int l = 0; l < P8EST_FACES; ++l) {
      if (!((shape[c] >> (kCenterBit + l)) & 1)) continue;
      add_hanging(midpoint(octant[kOctantFaceCorners[l][0]], octant[kOctantFaceCorners[l][2]]));
    }
    m.cell_node_offset.push_back(static_cast<Index>(m.cell_nodes.size()));
  }

  // Faces, as the cells' faces first reach them. A face is found by its
  // center's canonical lattice point (face_center), so the two cells across
  // it reach the same one.
  std::unordered_map<Lattice, Index, LatticeHash> face_at;
  face_at.reserve(static_cast<std::size_t>(num_cells) * 3);
  m.cell_faces.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  m.cell_face_offset.reserve(static_cast<std::size_t>(num_cells) + 1);
  m.cell_face_corners.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES * 4);
  m.cell_face_corner_offset.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES + 1);
  m.cell_face_side.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  std::vector<int> face_side;  // the side of the cell that created each face
  std::vector<Lattice> face_center_of;  // each face's canonical center
  // Adds the cell face of cell c on side l with these nodes, outward from c.
  const auto add_cell_face = [&](Index c, int l, const std::vector<Lattice>& points) {
    const Lattice center = key(face_center(points));
    const auto [it, created] = face_at.emplace(center, m.num_faces());
    const Index f = it->second;
    if (created) {
      face_center_of.push_back(center);
      for (const Lattice& p : points) m.face_nodes.push_back(node_at.at(key(p)));
      m.face_node_offset.push_back(static_cast<Index>(m.face_nodes.size()));
      m.face_owner.push_back(c);
      m.face_neighbor.push_back(mesh::kNoCell);
      const p4est_topidx_t tree = leaves[c].tree;
      const bool boundary = on_box(c, l) && !across_of(tree, leaves[c].quad, l);
      m.face_boundary.push_back(boundary ? L.blocks[L.tree_block[tree]].side_tag[l]
                                         : mesh::kInteriorFace);
      face_side.push_back(l);
    } else if (m.face_boundary[f] != mesh::kInteriorFace ||
               m.face_neighbor[f] != mesh::kNoCell || m.face_owner[f] == c) {
      throw std::logic_error("Forest::mesh: a face reached by more than two cells");
    } else {
      m.face_neighbor[f] = c;
    }
    m.cell_faces.push_back(f);
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    for (const Lattice& p : points) {
      const Index node = node_at.at(key(p));
      Index k = 0;
      while (nodes[k] != node) ++k;
      m.cell_face_corners.push_back(m.cell_node_offset[c] + k);
    }
    m.cell_face_corner_offset.push_back(static_cast<Index>(m.cell_face_corners.size()));
    m.cell_face_side.push_back(l);
  };
  for (Index c = 0; c < cells; ++c) {
    const auto& octant = corners[c];
    for (int l = 0; l < P8EST_FACES; ++l) {
      side_polygons(octant, l, node_of, [&](const std::vector<Lattice>& points) {
        add_cell_face(c, l, points);
      });
    }
    m.cell_face_offset.push_back(static_cast<Index>(m.cell_faces.size()));
  }

  // External faces: a ghost's face whose other cell is on no local leaf. The
  // face belongs to the lower of its two cells in global order, as on one
  // rank; when that is the leaf across, its nodes take that leaf's order, in
  // its own block. The leaf across is level with the ghost, coarser (its
  // parent) or finer (a child of it, on a side split in four), and is before
  // the ghost iff the octant level with it across the side is (an octant and
  // its descendants are contiguous in p4est's order, and the ghost is in
  // none): by tree, then Morton order.
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] != mesh::kInteriorFace || m.face_neighbor[f] != mesh::kNoCell) continue;
    const Index c = m.face_owner[f];
    if (c >= owned_first && c < owned_last) {
      throw std::logic_error("Forest::mesh: an interior face with one cell");
    }
    const Leaf& ghost_leaf = leaves[c];
    const std::optional<Across> a = across_of(ghost_leaf.tree, ghost_leaf.quad, face_side[f]);
    if (!a) throw std::logic_error("Forest::mesh: an interior face with no tree across");
    if (a->tree != ghost_leaf.tree ? a->tree > ghost_leaf.tree
                                   : p8est_quadrant_compare(&a->quad, &ghost_leaf.quad) > 0) {
      continue;
    }
    const std::int64_t len = P8EST_QUADRANT_LEN(fm.cell_level[c]);
    const Lattice center = face_center_of[f];
    std::vector<Lattice> owner_points;
    if ((shape[c] >> (kCenterBit + face_side[f])) & 1) {
      // A finer leaf: its whole side, which has no hanging node (2:1).
      for (int i = 0; i < 4; ++i) {
        p8est_quadrant_t child;
        p8est_quadrant_child(&a->quad, &child, p8est_face_corners[a->side][i]);
        const auto octant = octant_at(octant_origin(L, a->tree, child), len / 2);
        std::vector<Lattice> side;
        for (const int k : kOctantFaceCorners[a->side]) side.push_back(octant[k]);
        if (key(face_center(side)) == center) owner_points = side;
      }
    } else if ((shape[c] >> (kCoarserBit + face_side[f])) & 1) {
      // A coarser leaf: the quarter of its split side that is this face.
      p8est_quadrant_t parent;
      p8est_quadrant_parent(&a->quad, &parent);
      side_polygons(octant_at(octant_origin(L, a->tree, parent), 2 * len), a->side,
                    [&](const Lattice&) { return Index{0}; },
                    [&](const std::vector<Lattice>& quarter) {
                      if (key(face_center(quarter)) == center) owner_points = quarter;
                    });
    } else {
      side_polygons(octant_at(octant_origin(L, a->tree, a->quad), len), a->side, node_of,
                    [&](const std::vector<Lattice>& side) { owner_points = side; });
    }
    if (owner_points.size() != static_cast<std::size_t>(m.face_nodes_of(f).size())) {
      throw std::logic_error("Forest::mesh: an external face's owner side does not match it");
    }
    for (std::size_t k = 0; k < owner_points.size(); ++k) {
      m.face_nodes[static_cast<std::size_t>(m.face_node_offset[f]) + k] =
          node_at.at(key(owner_points[k]));
    }
    m.face_owner[f] = mesh::kNoCell;
    m.face_neighbor[f] = c;
  }

  if (ghost) {
    auto part = std::make_shared<mesh::Partition>();
    part->owned_first = owned_first;
    part->owned_last = owned_last;
    part->cell_global.reserve(static_cast<std::size_t>(num_cells));
    for (const Leaf& leaf : leaves) {
      part->cell_global.push_back(p8est_->global_first_quadrant[leaf.rank] + leaf.local_num);
    }
    part->global_cells = p8est_->global_num_quadrants;
    part->node_internal.assign(m.num_nodes(), 0);
    for (Index c = owned_first; c < owned_last; ++c) {
      for (const Index p : m.cell_nodes_of(c)) part->node_internal[p] = 1;
    }
    part->node_owned.assign(m.num_nodes(), 0);
    long owned_nodes = 0;
    for (Index p = 0; p < m.num_nodes(); ++p) {
      const Index first = first_corner_cell[p];
      part->node_owned[p] = part->node_internal[p] && first >= owned_first && first < owned_last;
      owned_nodes += part->node_owned[p];
    }
    part->global_nodes = sync::global_sum(owned_nodes);
    // The cells: p4est's ghosts from each rank, and its mirrors to each rank,
    // both in global order.
    for (int q = 0; q < ranks; ++q) {
      const p4est_locidx_t r0 = ghost->proc_offsets[q], r1 = ghost->proc_offsets[q + 1];
      const p4est_locidx_t s0 = ghost->mirror_proc_offsets[q];
      const p4est_locidx_t s1 = ghost->mirror_proc_offsets[q + 1];
      if (r0 == r1 && s0 == s1) continue;
      part->cells.ranks.push_back(q);
      for (p4est_locidx_t i = s0; i < s1; ++i) {
        const p8est_quadrant_t* mq =
            p8est_quadrant_array_index(&ghost->mirrors, ghost->mirror_proc_mirrors[i]);
        part->cells.send.push_back(static_cast<int>(owned_first + mq->p.piggy3.local_num));
      }
      part->cells.send_offset.push_back(static_cast<int>(part->cells.send.size()));
      for (p4est_locidx_t g = r0; g < r1; ++g) {
        part->cells.recv.push_back(g < lower ? g : static_cast<int>(g + owned_count));
      }
      part->cells.recv_offset.push_back(static_cast<int>(part->cells.recv.size()));
    }
    // The external nodes, each from the owner of the first ghost it is a node
    // of, named there by that cell and its corner.
    std::vector<int> wanted, owners;
    std::vector<sync::HaloKey> keys;
    std::vector<char> asked(m.num_nodes(), 0);
    for (Index c = 0; c < cells; ++c) {
      if (c >= owned_first && c < owned_last) continue;
      const mesh::IndexRange nodes = m.cell_nodes_of(c);
      for (Index k = 0; k < nodes.size(); ++k) {
        const Index p = nodes[k];
        if (part->node_internal[p] || asked[p]) continue;
        asked[p] = 1;
        wanted.push_back(p);
        owners.push_back(leaves[c].rank);
        keys.push_back({leaves[c].local_num, k});
      }
    }
    part->nodes = sync::make_halo(wanted, owners, keys, [&](const sync::HaloKey& key) {
      const auto cell = static_cast<Index>(owned_first + key[0]);
      return m.cell_nodes[m.cell_node_offset[cell] + key[1]];
    });
    m.partition = std::move(part);
  }
  return fm;
}

}  // namespace hydro::forest
