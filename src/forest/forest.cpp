#include "forest.hpp"

#include <p8est.h>
#include <p8est_ghost.h>
#include <p8est_iterate.h>

#include <array>
#include <cmath>
#include <limits>
#include <mutex>
#include <stdexcept>

namespace hydro::forest {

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

// What Forest::mesh collects from p8est_iterate. Cell c is the leaf at
// tree_offset[tree] + quadid. corner_group[8 c + k]: the corner visit
// that reached cell c's corner k (one per distinct corner); group_tree and
// group_corner: one octant corner of each visit. face_neighbor[6 c + l]: the
// cell across cell c's face l (mesh::kNoCell on the boundary), seen there as
// its face face_neighbor_face[6 c + l].
struct MeshScan {
  std::vector<mesh::Index> tree_offset;
  std::vector<mesh::Index> corner_group;
  std::vector<p4est_topidx_t> group_tree;
  std::vector<int> group_corner;
  std::vector<mesh::Index> face_neighbor;
  std::vector<int> face_neighbor_face;
};

void scan_corner(p8est_iter_corner_info_t* info, void* user_data) {
  auto* scan = static_cast<MeshScan*>(user_data);
  const auto group = static_cast<mesh::Index>(scan->group_tree.size());
  const auto* sides = reinterpret_cast<const p8est_iter_corner_side_t*>(info->sides.array);
  scan->group_tree.push_back(sides[0].treeid);
  scan->group_corner.push_back(sides[0].corner);
  for (std::size_t n = 0; n < info->sides.elem_count; ++n) {
    const mesh::Index cell = scan->tree_offset[sides[n].treeid] + sides[n].quadid;
    scan->corner_group[P8EST_CHILDREN * cell + sides[n].corner] = group;
  }
}

void scan_face(p8est_iter_face_info_t* info, void* user_data) {
  auto* scan = static_cast<MeshScan*>(user_data);
  const auto* sides = reinterpret_cast<const p8est_iter_face_side_t*>(info->sides.array);
  const auto cell_of = [&](const p8est_iter_face_side_t& side) {
    return scan->tree_offset[side.treeid] + side.is.full.quadid;
  };
  // Forest::mesh rejects refined leaves first, so no side hangs.
  if (info->sides.elem_count == 1) {
    scan->face_neighbor[P8EST_FACES * cell_of(sides[0]) + sides[0].face] = mesh::kNoCell;
    return;
  }
  for (int n = 0; n < 2; ++n) {
    const p8est_iter_face_side_t& self = sides[n];
    const p8est_iter_face_side_t& other = sides[1 - n];
    const mesh::Index slot = P8EST_FACES * cell_of(self) + self.face;
    scan->face_neighbor[slot] = cell_of(other);
    scan->face_neighbor_face[slot] = other.face;
  }
}

}  // namespace

Forest::Forest(int nx, int ny, int nz) : nx_(nx), ny_(ny), nz_(nz) {
  if (nx < 1 || ny < 1 || nz < 1) {
    throw std::invalid_argument("Forest: brick dimensions must be >= 1");
  }
  init_p4est_once();
  conn_ = p8est_connectivity_new_brick(nx, ny, nz, 0, 0, 0);
  p8est_ = p8est_new(sc_MPI_COMM_WORLD, conn_, 0, nullptr, nullptr);

  // A brick's vertices sit at integer coordinates; a tree's first corner
  // is its brick position.
  tree_at_.assign(static_cast<std::size_t>(nx) * ny * nz, -1);
  for (p4est_topidx_t t = 0; t < conn_->num_trees; ++t) {
    const double* v = conn_->vertices + 3 * conn_->tree_to_vertex[P8EST_CHILDREN * t];
    const auto i = static_cast<int>(std::lround(v[0]));
    const auto j = static_cast<int>(std::lround(v[1]));
    const auto k = static_cast<int>(std::lround(v[2]));
    tree_at_[static_cast<std::size_t>(i + nx * (j + ny * k))] = t;
  }
}

Forest::~Forest() {
  p8est_destroy(p8est_);
  p8est_connectivity_destroy(conn_);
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

void Forest::balance() { p8est_balance(p8est_, P8EST_CONNECT_FULL, nullptr); }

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
  const std::int64_t num_cells = p8est_->local_num_quadrants;
  // The flat face-corner indices, 24 per cell, must fit in Index.
  if (num_cells > std::numeric_limits<Index>::max() / (P8EST_FACES * 4)) {
    throw std::invalid_argument("Forest::mesh: too many cells for Index");
  }

  ForestMesh fm;
  fm.cell_tree.reserve(num_cells);
  fm.cell_level.reserve(num_cells);
  MeshScan scan;
  scan.tree_offset.assign(conn_->num_trees, 0);
  for (p4est_topidx_t t = p8est_->first_local_tree; t <= p8est_->last_local_tree; ++t) {
    p8est_tree_t* tree = p8est_tree_array_index(p8est_->trees, t);
    scan.tree_offset[t] = static_cast<Index>(tree->quadrants_offset);
    for (std::size_t q = 0; q < tree->quadrants.elem_count; ++q) {
      const p8est_quadrant_t* quad = p8est_quadrant_array_index(&tree->quadrants, q);
      if (quad->level != 0) {
        throw std::invalid_argument(
            "Forest::mesh: refined leaves (hanging nodes) are not supported yet");
      }
      fm.cell_tree.push_back(t);
      fm.cell_level.push_back(quad->level);
    }
  }
  scan.corner_group.assign(static_cast<std::size_t>(num_cells) * P8EST_CHILDREN, -1);
  scan.face_neighbor.assign(static_cast<std::size_t>(num_cells) * P8EST_FACES, mesh::kNoCell);
  scan.face_neighbor_face.assign(static_cast<std::size_t>(num_cells) * P8EST_FACES, -1);
  p8est_iterate(p8est_, nullptr, &scan, nullptr, scan_face, nullptr, scan_corner);

  mesh::Mesh& m = fm.mesh;
  const auto cells = static_cast<Index>(num_cells);

  // Nodes, in the order the cells' corners first reach them. A corner of a
  // level-0 octant is its tree's corner, a brick vertex at integer
  // coordinates: the structured node there.
  std::vector<Index> group_node(scan.group_tree.size(), -1);
  m.cell_nodes.reserve(static_cast<std::size_t>(num_cells) * P8EST_CHILDREN);
  m.cell_node_offset.reserve(num_cells + 1);
  for (Index c = 0; c < cells; ++c) {
    for (int k = 0; k < P8EST_CHILDREN; ++k) {
      const Index group = scan.corner_group[P8EST_CHILDREN * c + k];
      Index& node = group_node[group];
      if (node < 0) {
        node = m.num_nodes();
        const p4est_topidx_t vertex =
            conn_->tree_to_vertex[P8EST_CHILDREN * scan.group_tree[group] +
                                  scan.group_corner[group]];
        const double* v = conn_->vertices + 3 * vertex;
        const mesh::Vec3 x = mesh::structured_node_position(
            spec, static_cast<Index>(std::lround(v[0])), static_cast<Index>(std::lround(v[1])),
            static_cast<Index>(std::lround(v[2])));
        m.node_x.push_back(x[0]);
        m.node_y.push_back(x[1]);
        m.node_z.push_back(x[2]);
      }
      m.cell_nodes.push_back(node);
    }
    m.cell_node_offset.push_back(static_cast<Index>(m.cell_nodes.size()));
  }

  // Faces, in the order the cells' faces first reach them, and each cell's
  // face corners.
  std::vector<Index> face_of(static_cast<std::size_t>(num_cells) * P8EST_FACES, -1);
  m.cell_faces.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES);
  m.cell_face_offset.reserve(num_cells + 1);
  m.cell_face_corners.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES * 4);
  m.cell_face_corner_offset.reserve(static_cast<std::size_t>(num_cells) * P8EST_FACES + 1);
  for (Index c = 0; c < cells; ++c) {
    const Index first_corner = m.cell_node_offset[c];
    for (int l = 0; l < P8EST_FACES; ++l) {
      const Index slot = P8EST_FACES * c + l;
      if (face_of[slot] < 0) {
        face_of[slot] = m.num_faces();
        const Index neighbor = scan.face_neighbor[slot];
        if (neighbor != mesh::kNoCell) {
          face_of[P8EST_FACES * neighbor + scan.face_neighbor_face[slot]] = face_of[slot];
        }
        for (const int k : kOctantFaceCorners[l]) {
          m.face_nodes.push_back(m.cell_nodes[first_corner + k]);
        }
        m.face_node_offset.push_back(static_cast<Index>(m.face_nodes.size()));
        m.face_owner.push_back(c);
        m.face_neighbor.push_back(neighbor);
        // A level-0 octant's face is its tree's, and a brick's trees all
        // share one orientation: a boundary face's side is its local face.
        m.face_boundary.push_back(neighbor == mesh::kNoCell ? l : mesh::kInteriorFace);
      }
      m.cell_faces.push_back(face_of[slot]);
      for (const int k : kOctantFaceCorners[l]) m.cell_face_corners.push_back(first_corner + k);
      m.cell_face_corner_offset.push_back(static_cast<Index>(m.cell_face_corners.size()));
    }
    m.cell_face_offset.push_back(static_cast<Index>(m.cell_faces.size()));
  }
  return fm;
}

}  // namespace hydro::forest
