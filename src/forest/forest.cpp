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
#include <memory>
#include <mutex>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "sync.hpp"

namespace hydro::forest {

static_assert(kRootLength == P8EST_ROOT_LEN, "forest.hpp's kRootLength is not p4est's");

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

// The position of a lattice point: mesh::structured_position at its
// coordinates in base cells.
mesh::Vec3 box_position(const mesh::StructuredMeshSpec& spec, const Lattice& p) {
  constexpr double kRoot = P8EST_ROOT_LEN;
  // Exact: the coordinates are integers below 2^53, kRoot a power of 2.
  return mesh::structured_position(spec, static_cast<double>(p.x) / kRoot,
                                   static_cast<double>(p.y) / kRoot,
                                   static_cast<double>(p.z) / kRoot);
}

// What Forest::refine passes its refine callback, through user_pointer.
struct RefineByPosition {
  const mesh::StructuredMeshSpec* spec;
  const std::function<int(const mesh::Vec3&)>* level_at;
  const std::vector<std::array<int, 3>>* tree_brick;
};

int refine_by_position(p8est_t* p8est, p4est_topidx_t which_tree, p8est_quadrant_t* quadrant) {
  const auto* target = static_cast<const RefineByPosition*>(p8est->user_pointer);
  const auto& brick = (*target->tree_brick)[which_tree];
  const p4est_qcoord_t half = P8EST_QUADRANT_LEN(quadrant->level) / 2;
  const Lattice center = {std::int64_t{brick[0]} * P8EST_ROOT_LEN + quadrant->x + half,
                          std::int64_t{brick[1]} * P8EST_ROOT_LEN + quadrant->y + half,
                          std::int64_t{brick[2]} * P8EST_ROOT_LEN + quadrant->z + half};
  const int level = std::min((*target->level_at)(box_position(*target->spec, center)),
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

Lattice shifted(Lattice p, int axis, std::int64_t delta) {
  (axis == 0 ? p.x : axis == 1 ? p.y : p.z) += delta;
  return p;
}

// Twice a face's center (the sum of its lowest and highest corners): with
// its normal axis, what finds a face from either of its cells.
Lattice face_key(const std::vector<Lattice>& points) {
  Lattice lo = points[0], hi = points[0];
  for (const Lattice& p : points) {
    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
  }
  return {lo.x + hi.x, lo.y + hi.y, lo.z + hi.z};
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

}  // namespace

Forest::Forest(int nx, int ny, int nz, Ranks ranks) : nx_(nx), ny_(ny), nz_(nz) {
  if (nx < 1 || ny < 1 || nz < 1) {
    throw std::invalid_argument("Forest: brick dimensions must be >= 1");
  }
  init_p4est_once();
  conn_.reset(p8est_connectivity_new_brick(nx, ny, nz, 0, 0, 0), p8est_connectivity_destroy);
  p8est_ = p8est_new(ranks == Ranks::All ? sc_MPI_COMM_WORLD : sc_MPI_COMM_SELF, conn_.get(), 0,
                     nullptr, nullptr);

  // A brick's vertices sit at integer coordinates; a tree's first corner
  // is its brick position.
  tree_at_.assign(static_cast<std::size_t>(nx) * ny * nz, -1);
  tree_brick_.reserve(conn_->num_trees);
  for (p4est_topidx_t t = 0; t < conn_->num_trees; ++t) {
    const double* v = conn_->vertices + 3 * conn_->tree_to_vertex[P8EST_CHILDREN * t];
    const auto i = static_cast<int>(std::lround(v[0]));
    const auto j = static_cast<int>(std::lround(v[1]));
    const auto k = static_cast<int>(std::lround(v[2]));
    tree_at_[static_cast<std::size_t>(i + nx * (j + ny * k))] = t;
    tree_brick_.push_back({i, j, k});
  }
}

Forest::~Forest() {
  // The forest before the connectivity it borrows (conn_, a member,
  // outlives this body).
  if (p8est_ != nullptr) p8est_destroy(p8est_);
}

Forest::Forest(const Forest& other)
    : nx_(other.nx_),
      ny_(other.ny_),
      nz_(other.nz_),
      tree_at_(other.tree_at_),
      tree_brick_(other.tree_brick_),
      conn_(other.conn_),
      p8est_(p8est_copy(other.p8est_, 0)) {}

Forest::Forest(Forest&& other) noexcept
    : nx_(other.nx_),
      ny_(other.ny_),
      nz_(other.nz_),
      tree_at_(std::move(other.tree_at_)),
      tree_brick_(std::move(other.tree_brick_)),
      conn_(std::move(other.conn_)),
      p8est_(other.p8est_) {
  other.p8est_ = nullptr;
}

Forest& Forest::operator=(Forest other) {
  std::swap(nx_, other.nx_);
  std::swap(ny_, other.ny_);
  std::swap(nz_, other.nz_);
  std::swap(tree_at_, other.tree_at_);
  std::swap(tree_brick_, other.tree_brick_);
  std::swap(conn_, other.conn_);
  std::swap(p8est_, other.p8est_);
  return *this;
}

std::int64_t Forest::num_trees() const { return conn_->num_trees; }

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

std::int64_t Forest::tree_at(int i, int j, int k) const {
  if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) {
    throw std::out_of_range("Forest::tree_at: outside the brick");
  }
  return tree_at_[static_cast<std::size_t>(i + nx_ * (j + ny_ * k))];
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

void Forest::refine(const mesh::StructuredMeshSpec& spec,
                    const std::function<int(const mesh::Vec3&)>& level_at) {
  mesh::check_structured_spec(spec);
  if (spec.nx != nx_ || spec.ny != ny_ || spec.nz != nz_) {
    throw std::invalid_argument("Forest::refine: the mesh's cell counts are not the brick's");
  }
  RefineByPosition target{&spec, &level_at, &tree_brick_};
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
  using mesh::Index;
  mesh::check_structured_spec(spec);
  if (spec.nx != nx_ || spec.ny != ny_ || spec.nz != nz_) {
    throw std::invalid_argument("Forest::mesh: the mesh's cell counts are not the brick's");
  }
  if (spec.mapping == mesh::MeshMapping::Polar && spec.x_min == 0.0) {
    throw std::invalid_argument(
        "Forest::mesh: a polar mesh down to r = 0 has an axis; the forest cannot merge its "
        "nodes (use the structured producer)");
  }
  if (!is_balanced()) {
    throw std::invalid_argument("Forest::mesh: the forest is not 2:1 balanced");
  }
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
    const auto& brick = tree_brick_[leaf.tree];
    const p8est_quadrant_t* quad = &leaf.quad;
    const Lattice first = {std::int64_t{brick[0]} * P8EST_ROOT_LEN + quad->x,
                           std::int64_t{brick[1]} * P8EST_ROOT_LEN + quad->y,
                           std::int64_t{brick[2]} * P8EST_ROOT_LEN + quad->z};
    leaf_at.emplace(LeafPlace{first, quad->level}, static_cast<Index>(corners.size()));
    corners.push_back(octant_at(first, P8EST_QUADRANT_LEN(quad->level)));
    fm.cell_origin.push_back({first.x, first.y, first.z});
    fm.cell_tree.push_back(leaf.tree);
    fm.cell_level.push_back(quad->level);
  }
  m.cell_level = fm.cell_level;
  const auto cells = static_cast<Index>(num_cells);

  // Nodes: every node is a corner of some leaf, numbered as the cells'
  // corners first reach it (with the cell that does); a ghost's hanging node
  // that is no local leaf's corner is added when its cell's nodes are.
  std::unordered_map<Lattice, Index, LatticeHash> node_at;
  node_at.reserve(static_cast<std::size_t>(num_cells) * 2);
  std::vector<Index> first_corner_cell;
  const auto add_node = [&](const Lattice& p, Index first_cell) {
    const Index id = m.num_nodes();
    node_at.emplace(p, id);
    fm.node_lattice.push_back({p.x, p.y, p.z});
    fm.node_hanging.push_back(false);
    first_corner_cell.push_back(first_cell);
    const mesh::Vec3 x = box_position(spec, p);
    m.node_x.push_back(x[0]);
    m.node_y.push_back(x[1]);
    m.node_z.push_back(x[2]);
    return id;
  };
  for (Index c = 0; c < cells; ++c) {
    for (const Lattice& p : corners[c]) {
      if (node_at.count(p) == 0) add_node(p, c);
    }
  }
  const auto node_of = [&](const Lattice& p) {
    const auto it = node_at.find(p);
    return it == node_at.end() ? Index{-1} : it->second;
  };

  // Each cell's shape: this rank's from its leaves and ghosts (every leaf
  // touching one of its cells is local), a ghost's from its owner.
  const std::array<std::int64_t, 3> brick_end = {std::int64_t{nx_} * P8EST_ROOT_LEN,
                                                 std::int64_t{ny_} * P8EST_ROOT_LEN,
                                                 std::int64_t{nz_} * P8EST_ROOT_LEN};
  std::vector<CellShape> shape(static_cast<std::size_t>(num_cells), 0);
  for (Index c = owned_first; c < owned_last; ++c) {
    const auto& octant = corners[c];
    CellShape s = 0;
    for (int e = 0; e < P8EST_EDGES; ++e) {
      const Lattice mid =
          midpoint(octant[p8est_edge_corners[e][0]], octant[p8est_edge_corners[e][1]]);
      if (node_of(mid) >= 0) s |= CellShape{1} << e;
    }
    const std::int64_t len = P8EST_QUADRANT_LEN(fm.cell_level[c]);
    for (int l = 0; l < P8EST_FACES; ++l) {
      const Lattice center =
          midpoint(octant[kOctantFaceCorners[l][0]], octant[kOctantFaceCorners[l][2]]);
      if (node_of(center) >= 0) {
        s |= CellShape{1} << (kCenterBit + l);
        continue;
      }
      const int axis = l / 2;
      const std::int64_t plane = coordinate(octant[kOctantFaceCorners[l][0]], axis);
      if (plane == 0 || plane == brick_end[axis]) continue;
      const Lattice across = shifted(Lattice{fm.cell_origin[c][0], fm.cell_origin[c][1],
                                             fm.cell_origin[c][2]},
                                     axis, (l & 1) ? len : -len);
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
    for (const Lattice& p : octant) m.cell_nodes.push_back(node_at.at(p));
    const auto add_hanging = [&](const Lattice& point) {
      Index p = node_of(point);
      if (p < 0) p = add_node(point, -1);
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
  // normal axis and twice its center (the sum of its lowest and highest
  // corners), so the two cells across it reach the same one.
  std::array<std::unordered_map<Lattice, Index, LatticeHash>, 3> face_at;
  for (auto& map : face_at) map.reserve(static_cast<std::size_t>(num_cells));
  m.cell_faces.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  m.cell_face_offset.reserve(static_cast<std::size_t>(num_cells) + 1);
  m.cell_face_corners.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES * 4);
  m.cell_face_corner_offset.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES + 1);
  m.cell_face_side.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  std::vector<int> face_side;  // the side of the cell that created each face
  // Adds the cell face of cell c on side l with these nodes, outward from c.
  const auto add_cell_face = [&](Index c, int l, const std::vector<Lattice>& points) {
    const int axis = l / 2;
    const Lattice key = face_key(points);
    const auto [it, created] = face_at[axis].emplace(key, m.num_faces());
    const Index f = it->second;
    if (created) {
      for (const Lattice& p : points) m.face_nodes.push_back(node_at.at(p));
      m.face_node_offset.push_back(static_cast<Index>(m.face_nodes.size()));
      m.face_owner.push_back(c);
      m.face_neighbor.push_back(mesh::kNoCell);
      const std::int64_t plane = coordinate(points[0], axis);
      const bool boundary = plane == 0 || plane == brick_end[axis];
      m.face_boundary.push_back(boundary ? l : mesh::kInteriorFace);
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
      const Index node = node_at.at(p);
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

  // Whether the octant of `level` at brick lattice point `origin` comes before
  // the leaf (tree, quad) in p4est's order: by tree, then Morton order.
  const auto precedes = [&](const Lattice& origin, int level, p4est_topidx_t tree,
                            const p8est_quadrant_t& quad) {
    const std::int64_t i = origin.x / P8EST_ROOT_LEN, j = origin.y / P8EST_ROOT_LEN,
                       k = origin.z / P8EST_ROOT_LEN;
    const std::int64_t t = tree_at_[static_cast<std::size_t>(i + nx_ * (j + ny_ * k))];
    if (t != tree) return t < tree;
    p8est_quadrant_t a{};
    a.x = static_cast<p4est_qcoord_t>(origin.x - i * P8EST_ROOT_LEN);
    a.y = static_cast<p4est_qcoord_t>(origin.y - j * P8EST_ROOT_LEN);
    a.z = static_cast<p4est_qcoord_t>(origin.z - k * P8EST_ROOT_LEN);
    a.level = static_cast<std::int8_t>(level);
    return p8est_quadrant_compare(&a, &quad) < 0;
  };

  // External faces: a ghost's face whose other cell is on no local leaf. The
  // face belongs to the lower of its two cells in global order, as on one
  // rank; when that is the leaf across, its nodes take that leaf's order.
  // The leaf across is level with the ghost, coarser (its parent) or finer
  // (a child of it, on a side split in four), and is before the ghost iff
  // the octant level with it across the side is (an octant and its
  // descendants are contiguous in p4est's order, and the ghost is in none).
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] != mesh::kInteriorFace || m.face_neighbor[f] != mesh::kNoCell) continue;
    const Index c = m.face_owner[f];
    if (c >= owned_first && c < owned_last) {
      throw std::logic_error("Forest::mesh: an interior face with one cell");
    }
    const int l = face_side[f];
    const int axis = l / 2;
    const std::int64_t len = P8EST_QUADRANT_LEN(fm.cell_level[c]);
    const Lattice origin = {fm.cell_origin[c][0], fm.cell_origin[c][1], fm.cell_origin[c][2]};
    const Lattice across = shifted(origin, axis, (l & 1) ? len : -len);
    if (!precedes(across, fm.cell_level[c], leaves[c].tree, leaves[c].quad)) continue;
    const mesh::IndexRange fn = m.face_nodes_of(f);
    std::vector<Lattice> points;
    for (const Index p : fn) {
      const LatticePoint& q = fm.node_lattice[p];
      points.push_back({q[0], q[1], q[2]});
    }
    const Lattice key = face_key(points);
    const int opposite = l ^ 1;
    std::vector<Lattice> owner_points;
    if ((shape[c] >> (kCenterBit + l)) & 1) {
      // A finer leaf: its whole side, which has no hanging node (2:1).
      Lattice lo = points[0];
      for (const Lattice& p : points) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
      }
      const Lattice fine_origin = (l & 1) ? lo : shifted(lo, axis, -len / 2);
      for (const int k : kOctantFaceCorners[opposite]) {
        owner_points.push_back(octant_at(fine_origin, len / 2)[k]);
      }
    } else if ((shape[c] >> (kCoarserBit + l)) & 1) {
      // A coarser leaf: the quarter of its split side that is this face.
      const std::int64_t coarse = 2 * len;
      const Lattice coarse_origin = {across.x / coarse * coarse, across.y / coarse * coarse,
                                     across.z / coarse * coarse};
      side_polygons(octant_at(coarse_origin, coarse), opposite,
                    [&](const Lattice&) { return Index{0}; },
                    [&](const std::vector<Lattice>& quarter) {
                      if (face_key(quarter) == key) owner_points = quarter;
                    });
    } else {
      side_polygons(octant_at(across, len), opposite, node_of,
                    [&](const std::vector<Lattice>& side) { owner_points = side; });
    }
    if (owner_points.size() != points.size()) {
      throw std::logic_error("Forest::mesh: an external face's owner side does not match it");
    }
    for (std::size_t k = 0; k < points.size(); ++k) {
      m.face_nodes[static_cast<std::size_t>(m.face_node_offset[f]) + k] =
          node_at.at(owner_points[k]);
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
