#include "forest.hpp"

#include <p8est.h>
#include <p8est_ghost.h>
#include <p8est_iterate.h>

#include <cmath>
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

}  // namespace hydro::forest
