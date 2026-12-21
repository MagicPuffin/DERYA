#include "forest.hpp"

#include <p8est.h>
#include <p8est_bits.h>
#include <p8est_connectivity.h>
#include <p8est_iterate.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <unordered_map>
#include <utility>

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

}  // namespace

Forest::Forest(int nx, int ny, int nz) : nx_(nx), ny_(ny), nz_(nz) {
  if (nx < 1 || ny < 1 || nz < 1) {
    throw std::invalid_argument("Forest: brick dimensions must be >= 1");
  }
  init_p4est_once();
  conn_.reset(p8est_connectivity_new_brick(nx, ny, nz, 0, 0, 0), p8est_connectivity_destroy);
  p8est_ = p8est_new(sc_MPI_COMM_WORLD, conn_.get(), 0, nullptr, nullptr);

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
  return counts;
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
  const std::int64_t num_cells = p8est_->local_num_quadrants;
  // The flat face-corner indices, at most 24 faces of 4 nodes per cell, must
  // fit in Index.
  if (num_cells > std::numeric_limits<Index>::max() / (4 * P8EST_FACES * 4)) {
    throw std::invalid_argument("Forest::mesh: too many cells for Index");
  }

  ForestMesh fm;
  mesh::Mesh& m = fm.mesh;
  fm.cell_origin.reserve(num_cells);
  fm.cell_tree.reserve(num_cells);
  fm.cell_level.reserve(num_cells);
  // Each cell's 8 corners, as lattice points.
  std::vector<std::array<Lattice, P8EST_CHILDREN>> corners;
  corners.reserve(num_cells);
  for (p4est_topidx_t t = p8est_->first_local_tree; t <= p8est_->last_local_tree; ++t) {
    p8est_tree_t* tree = p8est_tree_array_index(p8est_->trees, t);
    const auto& brick = tree_brick_[t];
    for (std::size_t q = 0; q < tree->quadrants.elem_count; ++q) {
      const p8est_quadrant_t* quad = p8est_quadrant_array_index(&tree->quadrants, q);
      const std::int64_t len = P8EST_QUADRANT_LEN(quad->level);
      const Lattice first = {std::int64_t{brick[0]} * P8EST_ROOT_LEN + quad->x,
                             std::int64_t{brick[1]} * P8EST_ROOT_LEN + quad->y,
                             std::int64_t{brick[2]} * P8EST_ROOT_LEN + quad->z};
      std::array<Lattice, P8EST_CHILDREN> octant;
      for (int k = 0; k < P8EST_CHILDREN; ++k) {
        octant[k] = {first.x + (k & 1) * len, first.y + ((k >> 1) & 1) * len,
                     first.z + (k >> 2) * len};
      }
      corners.push_back(octant);
      fm.cell_origin.push_back({first.x, first.y, first.z});
      fm.cell_tree.push_back(t);
      fm.cell_level.push_back(quad->level);
    }
  }
  const auto cells = static_cast<Index>(num_cells);

  // Nodes: every node is a corner of some leaf, numbered as the cells'
  // corners first reach it.
  std::unordered_map<Lattice, Index, LatticeHash> node_at;
  node_at.reserve(static_cast<std::size_t>(num_cells) * 2);
  for (Index c = 0; c < cells; ++c) {
    for (const Lattice& p : corners[c]) {
      if (node_at.emplace(p, m.num_nodes()).second) {
        fm.node_lattice.push_back({p.x, p.y, p.z});
        const mesh::Vec3 x = box_position(spec, p);
        m.node_x.push_back(x[0]);
        m.node_y.push_back(x[1]);
        m.node_z.push_back(x[2]);
      }
    }
  }
  const auto node_of = [&](const Lattice& p) {
    const auto it = node_at.find(p);
    return it == node_at.end() ? Index{-1} : it->second;
  };
  fm.node_hanging.assign(m.num_nodes(), false);

  // Each cell's nodes: the corners, then the edge- and face-hanging nodes.
  m.cell_nodes.reserve(static_cast<std::size_t>(num_cells) * P8EST_CHILDREN);
  m.cell_node_offset.reserve(num_cells + 1);
  for (Index c = 0; c < cells; ++c) {
    const auto& octant = corners[c];
    for (const Lattice& p : octant) m.cell_nodes.push_back(node_at.at(p));
    for (int e = 0; e < P8EST_EDGES; ++e) {
      const Index p = node_of(midpoint(octant[p8est_edge_corners[e][0]],
                                       octant[p8est_edge_corners[e][1]]));
      if (p < 0) continue;
      m.cell_nodes.push_back(p);
      fm.node_hanging[p] = true;
    }
    for (int l = 0; l < P8EST_FACES; ++l) {
      const Index p = node_of(midpoint(octant[kOctantFaceCorners[l][0]],
                                       octant[kOctantFaceCorners[l][2]]));
      if (p < 0) continue;
      m.cell_nodes.push_back(p);
      fm.node_hanging[p] = true;
    }
    m.cell_node_offset.push_back(static_cast<Index>(m.cell_nodes.size()));
  }

  // Faces, as the cells' faces first reach them. A face is found by its
  // normal axis and twice its center (the sum of its lowest and highest
  // corners), so the two cells across it reach the same one.
  std::array<std::unordered_map<Lattice, Index, LatticeHash>, 3> face_at;
  for (auto& map : face_at) map.reserve(static_cast<std::size_t>(num_cells));
  const std::array<std::int64_t, 3> brick_end = {std::int64_t{nx_} * P8EST_ROOT_LEN,
                                                 std::int64_t{ny_} * P8EST_ROOT_LEN,
                                                 std::int64_t{nz_} * P8EST_ROOT_LEN};
  m.cell_faces.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  m.cell_face_offset.reserve(num_cells + 1);
  m.cell_face_corners.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES * 4);
  m.cell_face_corner_offset.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES + 1);
  m.cell_face_side.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  std::vector<Lattice> polygon;
  polygon.reserve(8);
  // Adds the cell face of cell c on side l with these nodes, outward from c.
  const auto add_cell_face = [&](Index c, int l, const std::vector<Lattice>& points) {
    const int axis = l / 2;
    Lattice lo = points[0], hi = points[0];
    for (const Lattice& p : points) {
      lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
      hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    const Lattice key = {lo.x + hi.x, lo.y + hi.y, lo.z + hi.z};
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
      std::array<Lattice, 4> q;
      for (int i = 0; i < 4; ++i) q[i] = octant[kOctantFaceCorners[l][i]];
      const Lattice center = midpoint(q[0], q[2]);
      if (node_of(center) >= 0) {
        // Against four finer leaves: their corners at the edge midpoints too.
        for (int i = 0; i < 4; ++i) {
          polygon = {q[i], midpoint(q[i], q[(i + 1) % 4]), center,
                     midpoint(q[(i + 3) % 4], q[i])};
          add_cell_face(c, l, polygon);
        }
      } else {
        polygon.clear();
        for (int i = 0; i < 4; ++i) {
          polygon.push_back(q[i]);
          const Lattice mid = midpoint(q[i], q[(i + 1) % 4]);
          if (node_of(mid) >= 0) polygon.push_back(mid);
        }
        add_cell_face(c, l, polygon);
      }
    }
    m.cell_face_offset.push_back(static_cast<Index>(m.cell_faces.size()));
  }
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (m.face_boundary[f] == mesh::kInteriorFace && m.face_neighbor[f] == mesh::kNoCell) {
      throw std::logic_error("Forest::mesh: an interior face with one cell");
    }
  }
  return fm;
}

}  // namespace hydro::forest
