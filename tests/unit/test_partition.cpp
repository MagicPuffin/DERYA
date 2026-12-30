// Task 40: the MPI layer (sync) and each rank's mesh (mesh::Partition). Run
// by ctest on one rank, and on 2, 3 and 4 under mpirun in the MPI build
// ("[mpi]"). Every check that could fail on some ranks only is counted and
// summed over all ranks first, so that no rank stops early and leaves the
// others waiting at a collective call.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr.hpp"
#include "bc.hpp"
#include "block_layouts.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "sync.hpp"

using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::forest::LatticePoint;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
namespace sync = hydro::sync;

namespace {

// Mismatches over all ranks.
long everywhere(long local) { return sync::global_sum(local); }

}  // namespace

TEST_CASE("sync: reductions, collective failures, gathers", "[mpi]") {
  const int rank = sync::rank(), size = sync::size();
  CHECK(sync::global_reduce(1.0 + rank, sync::ReduceOp::Max) == size);
  CHECK(sync::global_reduce(1.0 + rank, sync::ReduceOp::Min) == 1.0);
  std::array<double, 2> both = {-1.0 * rank, 2.0 * rank};
  sync::global_reduce(both.data(), 2, sync::ReduceOp::Max);
  CHECK(both[0] == 0.0);
  CHECK(both[1] == 2.0 * (size - 1));
  CHECK(sync::global_sum(long{rank} + 1) == static_cast<long>(size) * (size + 1) / 2);
  CHECK(sync::global_max(long{rank}) == size - 1);
  CHECK(sync::global_any(rank == size - 1));
  CHECK_FALSE(sync::global_any(false));

  // The lowest key wins, with its rank's message; no failure, no message.
  CHECK_FALSE(sync::first_failure(sync::kNoFailure, "unused"));
  const std::optional<std::string> first = sync::first_failure(
      rank == 0 ? sync::kNoFailure : 100 - rank, "rank " + std::to_string(rank));
  if (size == 1) {
    CHECK_FALSE(first);
  } else {
    REQUIRE(first);
    CHECK(*first == "rank " + std::to_string(size - 1));
  }
  // collectively: the lowest failing rank's message, everywhere.
  std::string caught;
  try {
    sync::collectively([&] {
      if (rank >= size / 2) throw std::invalid_argument("from " + std::to_string(rank));
    });
  } catch (const std::exception& e) {
    caught = e.what();
  }
  CHECK(caught == "from " + std::to_string(size / 2));

  // Gathers in rank order, rank r contributing r + 1 values r.
  const std::vector<int> mine(static_cast<std::size_t>(rank) + 1, rank);
  std::vector<int> expected;
  for (int r = 0; r < size; ++r) {
    expected.insert(expected.end(), static_cast<std::size_t>(r) + 1, r);
  }
  CHECK(sync::all_gather(mine) == expected);
  const std::vector<int> at_root = sync::gather(mine);
  CHECK(at_root == (rank == 0 ? expected : std::vector<int>{}));
  long value = rank == 0 ? 42 : -1;
  sync::broadcast(value);
  CHECK(value == 42);
  CHECK(sync::broadcast(std::string(rank == 0 ? "root" : "other")) == "root");
}

TEST_CASE("sync: a halo from requests sends owners' values to their ghosts", "[mpi]") {
  // Each rank owns entities 0..3 (value 10 rank + i) and holds, as ghosts
  // 4.., entity i of every other rank q, asked by the key (i, q).
  const int rank = sync::rank(), size = sync::size();
  std::vector<int> ghost, owner;
  std::vector<sync::HaloKey> key;
  std::vector<long> value = {10L * rank, 10L * rank + 1, 10L * rank + 2, 10L * rank + 3};
  for (int q = 0; q < size; ++q) {
    if (q == rank) continue;
    for (int i = 0; i < 4; i += 1 + q % 2) {
      ghost.push_back(static_cast<int>(value.size()));
      owner.push_back(q);
      key.push_back({i, q});
      value.push_back(-1);
    }
  }
  long bad_key = 0;
  const sync::Halo halo = sync::make_halo(ghost, owner, key, [&](const sync::HaloKey& k) {
    if (k[1] != rank) ++bad_key;
    return static_cast<int>(k[0]);
  });
  CHECK(everywhere(bad_key) == 0);
  sync::sync_ghosts(halo, value);
  long wrong = 0;
  for (std::size_t g = 0; g < ghost.size(); ++g) {
    wrong += value[ghost[g]] != 10L * owner[g] + key[g][0];
  }
  for (int i = 0; i < 4; ++i) wrong += value[i] != 10L * rank + i;
  CHECK(everywhere(wrong) == 0);

  // Flags raised on a ghost reach its owner: every rank flags its ghost of
  // entity 0 of the next rank.
  std::vector<char> flag(value.size(), 0);
  for (std::size_t g = 0; g < ghost.size(); ++g) {
    if (owner[g] == (rank + 1) % size && key[g][0] == 0) flag[ghost[g]] = 1;
  }
  sync::ghosts_to_owners_or(halo, flag);
  CHECK(everywhere(size > 1 && flag[0] != 1) == 0);
  CHECK(everywhere(flag[1] + flag[2] + flag[3]) == 0);
}

namespace {

// The forests compared: a brick (or, if any, the blocks), refined where
// level_at says, balanced, the parallel one then partitioned.
struct Case {
  const char* name;
  hydro::mesh::StructuredMeshSpec spec;
  std::function<int(const hydro::mesh::Vec3&)> level_at;
  std::vector<hydro::forest::Block> blocks = {};
};

// Levels 0 to max at random, by a hash of the leaf's center.
std::function<int(const hydro::mesh::Vec3&)> random_levels(unsigned seed, unsigned max) {
  const unsigned s0 = seed * 2654435761u;
  return [s0, max](const hydro::mesh::Vec3& x) {
    unsigned h = s0 ^ (static_cast<unsigned>(x[0] * 1000003) * 73856093u) ^
                 (static_cast<unsigned>(x[1] * 1000003) * 19349663u) ^
                 (static_cast<unsigned>(x[2] * 1000003) * 83492791u);
    h ^= h >> 13;
    h *= 0x5bd1e995u;
    h ^= h >> 15;
    return static_cast<int>(h % (max + 1));
  };
}

std::vector<Case> cases() {
  std::vector<Case> c;
  hydro::mesh::StructuredMeshSpec brick;
  brick.nx = 6;
  brick.ny = 5;
  brick.nz = 1;
  c.push_back({"uniform 6x5x1", brick, [](const auto&) { return 0; }});
  hydro::mesh::StructuredMeshSpec block;
  block.nx = 4;
  block.ny = 3;
  block.nz = 2;
  block.x_max = 4.0;
  block.y_max = 3.0;
  block.z_max = 2.0;
  // Two levels around one point and one level in a band: hanging faces and
  // edges of every kind, across the ranks' boundaries.
  c.push_back({"refined 4x3x2", block, [](const hydro::mesh::Vec3& x) {
                 const double dx = x[0] - 1.3, dy = x[1] - 1.6, dz = x[2] - 0.9;
                 if (dx * dx + dy * dy + dz * dz < 0.36) return 2;
                 return x[0] > 2.6 && x[0] < 3.2 ? 1 : 0;
               }});
  hydro::mesh::StructuredMeshSpec slab;
  slab.nx = 12;
  slab.ny = 1;
  slab.nz = 1;
  c.push_back({"refined slab 12x1x1", slab, [](const hydro::mesh::Vec3& x) {
                 return x[0] > 0.3 && x[0] < 0.55 ? 2 : (x[0] > 0.7 ? 1 : 0);
               }});
  hydro::mesh::StructuredMeshSpec cube;
  cube.nx = 3;
  cube.ny = 3;
  cube.nz = 3;
  c.push_back({"corner 3x3x3", cube, [](const hydro::mesh::Vec3& x) {
                 return x[0] + x[1] + x[2] < 0.9 ? 2 : (x[0] > 0.6 && x[2] > 0.5 ? 1 : 0);
               }});
  // Levels 0 to 3 at random (a hash of the leaf's center), two of 400 such
  // patterns that put a ghost against a coarser cell that is on no local
  // leaf and owns their face (found by a search): seed 231 on 2 and 4 ranks,
  // seed 24 on 3.
  // Fewer leaves than 4 ranks before the refinement: a rank with no leaf.
  hydro::mesh::StructuredMeshSpec tiny;
  tiny.nx = 3;
  c.push_back({"tiny 3x1x1", tiny, [](const hydro::mesh::Vec3& x) {
                 return x[0] > 0.3 && x[0] < 0.7 ? 1 : 0;
               }});
  for (const int seed : {231, 24}) {
    hydro::mesh::StructuredMeshSpec b;
    b.nx = 2 + seed % 3;
    b.ny = 2 + (seed / 3) % 2;
    b.nz = 1 + (seed / 6) % 2;
    const unsigned s0 = static_cast<unsigned>(seed) * 2654435761u;
    c.push_back({seed == 231 ? "random levels, seed 231" : "random levels, seed 24", b,
                 [s0](const hydro::mesh::Vec3& x) {
                   unsigned h = s0 ^ (static_cast<unsigned>(x[0] * 1000003) * 73856093u) ^
                                (static_cast<unsigned>(x[1] * 1000003) * 19349663u) ^
                                (static_cast<unsigned>(x[2] * 1000003) * 83492791u);
                   h ^= h >> 13;
                   h *= 0x5bd1e995u;
                   h ^= h >> 15;
                   return static_cast<int>(h % 4u);
                 }});
  }
  // Task 47: ghosts across blocks. Two cubes glued with a turn (the second
  // meets the first by its +y side), and the quarter disc, its 3 trees
  // around the junction edge; levels 0 to 2 at random.
  c.push_back({"two glued cubes", {}, random_levels(7, 2),
               hydro::test::rotated_pair(hydro::test::cube_rotations()[9], 2)});
  c.push_back({"quarter disc", {}, random_levels(11, 2), hydro::test::quarter_disc(2, 3)});
  return c;
}

// The forest of a case, its leaves repartitioned after the refinement or
// left where it put them (as a regrid leaves them, before its repartition).
ForestMesh build(const Case& c, Forest::Ranks ranks, bool repartition) {
  if (!c.blocks.empty()) {
    Forest f(c.blocks, ranks);
    f.refine(c.level_at);
    f.balance();
    if (repartition) f.partition();
    return f.mesh();
  }
  Forest f(c.spec.nx, c.spec.ny, c.spec.nz, ranks);
  f.refine(c.spec, c.level_at);
  f.balance();
  if (repartition) f.partition();
  return f.mesh(c.spec);
}

// The nodes of a face, as lattice points, in its order.
std::vector<LatticePoint> face_points(const ForestMesh& fm, Index f) {
  std::vector<LatticePoint> points;
  for (const Index p : fm.mesh.face_nodes_of(f)) points.push_back(fm.node_lattice[p]);
  return points;
}

}  // namespace

TEST_CASE("partition: each rank's cells and ghosts are the whole mesh's, bit for bit", "[mpi]") {
  // External faces owned by a cell on no local leaf: level with the ghost,
  // coarser, finer.
  std::array<long, 3> external{};
  // Faces between blocks with a ghost on them, and external ones.
  long ghost_across = 0, external_across = 0;
  for (const Case& c : cases()) {
    // The block of a cell (its origin's lattice x).
    std::vector<std::int64_t> origins;
    if (!c.blocks.empty()) {
      const Forest blocks(c.blocks, Forest::Ranks::ThisRank);
      for (int b = 0; b < blocks.num_blocks(); ++b) origins.push_back(blocks.block_origin(b));
    }
    const auto block_of = [&](const LatticePoint& o) {
      return std::upper_bound(origins.begin(), origins.end(), o[0]) - origins.begin();
    };
    for (const bool repartitioned : {true, false}) {
      INFO(c.name << (repartitioned ? ", repartitioned" : ", as refined") << ", on "
                  << sync::size() << " ranks, rank " << sync::rank());
      const ForestMesh whole = build(c, Forest::Ranks::ThisRank, false);
      const ForestMesh part = build(c, Forest::Ranks::All, repartitioned);
      const Mesh& w = whole.mesh;
      const Mesh& m = part.mesh;
      CHECK(w.partition == nullptr);
      CHECK((m.partition != nullptr) == (sync::size() > 1));
      CHECK(m.global_num_cells() == w.num_cells());
      CHECK(m.cell_level == part.cell_level);  // ghosts' too: the remap's fits read them
      const auto wv = hydro::lagrangian::cell_face_vectors(w);
      const auto mv = hydro::lagrangian::cell_face_vectors(m);
      std::map<LatticePoint, Index> whole_node;
      for (Index p = 0; p < w.num_nodes(); ++p) whole_node.emplace(whole.node_lattice[p], p);

      long wrong_cells = 0, wrong_faces = 0, wrong_vectors = 0, wrong_nodes = 0;
      for (Index c_local = 0; c_local < m.num_cells(); ++c_local) {
        const auto g = static_cast<Index>(m.global_cell(c_local));
        if (part.cell_origin[c_local] != whole.cell_origin[g] ||
            part.cell_level[c_local] != whole.cell_level[g]) {
          ++wrong_cells;
          continue;
        }
        // The nodes, in order.
        const auto a = m.cell_nodes_of(c_local), b = w.cell_nodes_of(g);
        bool same = a.size() == b.size();
        for (Index k = 0; same && k < a.size(); ++k) {
          same = part.node_lattice[a[k]] == whole.node_lattice[b[k]];
        }
        wrong_cells += !same;
        // The faces: side, corners, the face's nodes in its order and owner.
        const auto fa = m.cell_faces_of(c_local), fb = w.cell_faces_of(g);
        same = fa.size() == fb.size();
        for (Index l = 0; same && l < fa.size(); ++l) {
          const Index ja = m.cell_face_offset[c_local] + l, jb = w.cell_face_offset[g] + l;
          same = m.cell_face_side[ja] == w.cell_face_side[jb] &&
                 face_points(part, fa[l]) == face_points(whole, fb[l]) &&
                 (m.face_owner[fa[l]] == c_local) == (w.face_owner[fb[l]] == g) &&
                 m.face_boundary[fa[l]] == w.face_boundary[fb[l]];
          const auto ca = m.cell_face_corners_of(ja), cb = w.cell_face_corners_of(jb);
          same = same && ca.size() == cb.size();
          for (Index e = 0; same && e < ca.size(); ++e) {
            same = m.cell_face_corners[ca.first + e] - m.cell_node_offset[c_local] ==
                   w.cell_face_corners[cb.first + e] - w.cell_node_offset[g];
          }
        }
        wrong_faces += !same;
        // Each face corner's nodal face area vector, to the bit.
        const auto ea = m.face_corners(c_local), eb = w.face_corners(g);
        same = ea.size() == eb.size();
        for (Index e = 0; same && e < ea.size(); ++e) {
          same = std::memcmp(mv[ea.first + e].data(), wv[eb.first + e].data(),
                             sizeof(double) * 3) == 0;
        }
        wrong_vectors += !same;
      }
      for (Index p = 0; p < m.num_nodes(); ++p) {
        // A node's hanging flag is exact where all its cells are local.
        const auto it = whole_node.find(part.node_lattice[p]);
        if (it == whole_node.end()) {
          ++wrong_nodes;
          continue;
        }
        const Index q = it->second;
        wrong_nodes += m.node_x[p] != w.node_x[q] || m.node_y[p] != w.node_y[q] ||
                       m.node_z[p] != w.node_z[q] ||
                       (m.internal_node(p) && part.node_hanging[p] != whole.node_hanging[q]);
      }
      // The external faces whose owner, the cell across, is on no local leaf,
      // by its level against the ghost's: the three ways Forest::mesh orders
      // their nodes.
      std::map<std::vector<LatticePoint>, Index> whole_face;
      for (Index f = 0; f < w.num_faces(); ++f) {
        std::vector<LatticePoint> points = face_points(whole, f);
        std::sort(points.begin(), points.end());
        whole_face.emplace(points, f);
      }
      for (Index f = 0; f < m.num_faces() && repartitioned; ++f) {
        if (!m.external_face(f) || m.face_owner[f] != hydro::mesh::kNoCell) continue;
        std::vector<LatticePoint> points = face_points(part, f);
        std::sort(points.begin(), points.end());
        const Index g = whole_face.at(points);
        const int owner = whole.cell_level[w.face_owner[g]];
        const int ghost = whole.cell_level[w.face_neighbor[g]];
        ++external[owner == ghost ? 0 : owner < ghost ? 1 : 2];
        external_across += block_of(whole.cell_origin[w.face_owner[g]]) !=
                           block_of(whole.cell_origin[w.face_neighbor[g]]);
      }
      for (Index f = 0; f < m.num_faces() && !origins.empty(); ++f) {
        const Index a = m.face_owner[f], b = m.face_neighbor[f];
        if (a == hydro::mesh::kNoCell || b == hydro::mesh::kNoCell) continue;
        ghost_across += (!m.owns_cell(a) || !m.owns_cell(b)) &&
                        block_of(part.cell_origin[a]) != block_of(part.cell_origin[b]);
      }
      CHECK(everywhere(wrong_cells) == 0);
      CHECK(everywhere(wrong_faces) == 0);
      CHECK(everywhere(wrong_vectors) == 0);
      CHECK(everywhere(wrong_nodes) == 0);

      // This rank's cells are contiguous and every rank's cover the mesh in
      // order; this rank's owned nodes, in local order, then every rank's,
      // are the whole mesh's nodes in its numbering.
      std::vector<std::int64_t> owned_cells;
      for (const Index c_local : m.owned_cells()) owned_cells.push_back(m.global_cell(c_local));
      std::vector<std::int64_t> all_cells = sync::all_gather(owned_cells);
      long wrong_order = static_cast<long>(all_cells.size()) != w.num_cells();
      for (std::size_t i = 0; wrong_order == 0 && i < all_cells.size(); ++i) {
        wrong_order += all_cells[i] != static_cast<std::int64_t>(i);
      }
      std::vector<LatticePoint> owned_nodes;
      long wrong_internal = 0;
      std::vector<char> internal(m.num_nodes(), 0);
      for (const Index c_local : m.owned_cells()) {
        for (const Index p : m.cell_nodes_of(c_local)) internal[p] = 1;
      }
      for (Index p = 0; p < m.num_nodes(); ++p) {
        wrong_internal += m.internal_node(p) != (internal[p] != 0);
        wrong_internal += m.owns_node(p) && !m.internal_node(p);
        if (m.owns_node(p)) owned_nodes.push_back(part.node_lattice[p]);
      }
      const std::vector<LatticePoint> all_nodes = sync::all_gather(owned_nodes);
      CHECK(everywhere(wrong_internal) == 0);
      CHECK(all_nodes == whole.node_lattice);
      CHECK(everywhere(wrong_order) == 0);
      if (m.partition) CHECK(m.partition->global_nodes == w.num_nodes());

      // The halos: each ghost gets its owner's value, each external node its
      // owner's.
      std::vector<std::int64_t> global(m.num_cells(), -1);
      for (const Index c_local : m.owned_cells()) global[c_local] = m.global_cell(c_local);
      hydro::mesh::sync_ghost_cells(m, global);
      long wrong_halo = 0;
      for (Index c_local = 0; c_local < m.num_cells(); ++c_local) {
        wrong_halo += global[c_local] != m.global_cell(c_local);
      }
      std::vector<LatticePoint> lattice(m.num_nodes(), LatticePoint{-1, -1, -1});
      for (Index p = 0; p < m.num_nodes(); ++p) {
        if (m.internal_node(p)) lattice[p] = part.node_lattice[p];
      }
      hydro::mesh::sync_external_nodes(m, lattice);
      for (Index p = 0; p < m.num_nodes(); ++p) wrong_halo += lattice[p] != part.node_lattice[p];
      CHECK(everywhere(wrong_halo) == 0);
    }
  }
  // On 2, 3 and 4 ranks the cases above reach all three kinds, and ghosts
  // and external faces across blocks.
  if (sync::size() >= 2 && sync::size() <= 4) {
    for (long& n : external) n = everywhere(n);
    CHECK(external[0] > 0);
    CHECK(external[1] > 0);
    CHECK(external[2] > 0);
    CHECK(everywhere(ghost_across) > 0);
    CHECK(everywhere(external_across) > 0);
  }
}

TEST_CASE("partition: repartition carries each leaf's data, families kept together", "[mpi]") {
  const Case c = cases()[1];
  Forest f(c.spec.nx, c.spec.ny, c.spec.nz);
  f.refine(c.spec, c.level_at);
  f.balance();
  // Each leaf carries its global index; after the move, each leaf's datum is
  // its own (the global order does not change).
  const ForestMesh before = f.mesh(c.spec);
  std::vector<std::vector<unsigned char>> data;
  for (const Index c_local : before.mesh.owned_cells()) {
    const std::int64_t g = before.mesh.global_cell(c_local);
    const auto* bytes = reinterpret_cast<const unsigned char*>(&g);
    data.emplace_back(bytes, bytes + sizeof g);
  }
  const auto moved = f.partition(data);
  const ForestMesh after = f.mesh(c.spec);
  long wrong = static_cast<long>(moved.size()) != after.mesh.owned_cells().size();
  for (std::size_t i = 0; wrong == 0 && i < moved.size(); ++i) {
    std::int64_t g = -1;
    std::memcpy(&g, moved[i].data(), sizeof g);
    wrong += moved[i].size() != sizeof g ||
             g != after.mesh.global_cell(after.mesh.owned_cells().first + static_cast<Index>(i));
  }
  CHECK(everywhere(wrong) == 0);
  // Every family on one rank: coarsening every leaf gives the leaves one
  // rank gets.
  Forest whole(c.spec.nx, c.spec.ny, c.spec.nz, Forest::Ranks::ThisRank);
  whole.refine(c.spec, c.level_at);
  whole.balance();
  whole.adapt(std::vector<int>(static_cast<std::size_t>(whole.num_local_leaves()), -1));
  f.adapt(std::vector<int>(static_cast<std::size_t>(f.num_local_leaves()), -1));
  CHECK(f.num_leaves() == whole.num_leaves());
  CHECK(f.leaves_per_level() == whole.leaves_per_level());
}

namespace {

// A forest of random levels (0 to 2, by a hash of each leaf's center) on a
// box of 1 x 1 x 0.5 cells.
struct RandomCase {
  hydro::mesh::StructuredMeshSpec spec;
  unsigned seed;
};

unsigned mix(unsigned h) {
  h ^= h >> 13;
  h *= 0x5bd1e995u;
  h ^= h >> 15;
  return h;
}

unsigned hash_of(unsigned seed, double x, double y, double z) {
  return mix(seed ^ (static_cast<unsigned>(x * 1000003) * 73856093u) ^
             (static_cast<unsigned>(y * 1000003) * 19349663u) ^
             (static_cast<unsigned>(z * 1000003) * 83492791u));
}

hydro::mesh::StructuredMeshSpec random_box(unsigned seed) {
  hydro::mesh::StructuredMeshSpec b;
  b.nx = 2 + static_cast<int>(seed % 3);
  b.ny = 1 + static_cast<int>((seed / 3) % 2);
  b.nz = 1 + static_cast<int>((seed / 6) % 2);
  b.x_max = b.nx;
  b.y_max = b.ny;
  b.z_max = 0.5 * b.nz;
  return b;
}

// The case's forest on all ranks or on this one, its mesh with every node off
// the boundary moved by a function of its position (some cells non-star or
// tangled if the seed's amplitude is large), and a smooth state.
struct Built {
  Forest forest;
  ForestMesh topology;
  hydro::lagrangian::HydroState state;
  std::vector<hydro::lagrangian::Vec3> velocity;
};
Built build_random(unsigned seed, Forest::Ranks ranks) {
  const hydro::mesh::StructuredMeshSpec b = random_box(seed);
  Forest f(b.nx, b.ny, b.nz, ranks);
  f.refine(b, [seed](const hydro::mesh::Vec3& x) {
    return static_cast<int>(hash_of(seed, x[0], x[1], x[2]) % 3u);
  });
  f.balance();
  if (ranks == Forest::Ranks::All) f.partition();
  ForestMesh topology = f.mesh(b);
  Mesh m = std::move(topology.mesh);
  topology.mesh = Mesh{};
  const double amplitude = 0.04 * static_cast<double>(seed % 6);
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const double x = m.node_x[p], y = m.node_y[p], z = m.node_z[p];
    if (!(x > 0.0 && x < b.x_max && y > 0.0 && y < b.y_max && z > 0.0 && z < b.z_max)) continue;
    const unsigned h = hash_of(seed + 7u, x, y, z);
    m.node_x[p] += amplitude * (static_cast<double>(h % 1000u) / 500.0 - 1.0);
    m.node_y[p] += amplitude * (static_cast<double>((h / 1000u) % 1000u) / 500.0 - 1.0);
    m.node_z[p] += 0.5 * amplitude * std::sin(3.0 * x + y);
  }
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
    hydro::lagrangian::Vec3 x = {0.0, 0.0, 0.0};
    const auto nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      x[0] += m.node_x[p] / nodes.size();
      x[1] += m.node_y[p] / nodes.size();
      x[2] += m.node_z[p] / nodes.size();
    }
    rho[c] = 1.0 + 0.4 * std::sin(1.3 * x[0] + 2.0 * x[1]);
    vx[c] = 0.3 * std::cos(x[0] - x[2]);
    vy[c] = -0.2 * std::sin(2.0 * x[1]);
    vz[c] = 0.1 * x[0];
    eps[c] = 2.0 + std::cos(0.9 * x[0] + 4.0 * x[2]);
  }
  std::vector<hydro::lagrangian::Vec3> velocity(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) {
    velocity[p] = {0.5 + 2.0 * m.node_x[p] - m.node_y[p], 0.3 * m.node_z[p] - 0.7,
                   m.node_x[p] + m.node_y[p] + m.node_z[p]};
  }
  return {std::move(f), std::move(topology),
          hydro::lagrangian::make_state(std::move(m), rho, vx, vy, vz, eps), std::move(velocity)};
}

// A hash of an octant.
unsigned octant_hash(unsigned seed, const LatticePoint& o, int level) {
  return mix(seed * 31u + static_cast<unsigned>(o[0] >> 20) * 7919u +
             static_cast<unsigned>(o[1] >> 20) * 104729u +
             static_cast<unsigned>(o[2] >> 20) * 1299709u +
             static_cast<unsigned>(level) * 15485863u);
}

// The regrid's flags of the case: a third of the families coarsened (by a
// hash of their parent, so that all 8 siblings agree), a quarter of the
// other cells refined (by a hash of their own octant).
std::vector<int> random_flags(unsigned seed, const ForestMesh& t, hydro::mesh::Interval cells) {
  std::vector<int> flag;
  for (const Index c : cells) {
    const LatticePoint& o = t.cell_origin[c];
    const int level = t.cell_level[c];
    int f = 0;
    if (level > 0) {
      const std::int64_t len = hydro::forest::octant_length(level - 1);
      const LatticePoint parent = {o[0] / len * len, o[1] / len * len, o[2] / len * len};
      if (octant_hash(seed, parent, level - 1) % 3u == 0) f = -1;
    }
    if (f == 0 && level < 3 && octant_hash(seed + 1u, o, level) % 4u == 0) f = 1;
    flag.push_back(f);
  }
  return flag;
}

// A forest of blocks (Task 47): the glued cubes in rotation seed / 2 for an
// even seed, else the quarter disc, levels 0 to 2 at random, partitioned on
// all ranks; every node on no boundary face moved by a function of its
// position, each external node then its owner's (so every rank moves a node
// alike); a smooth state and node velocities.
Built build_blocks(unsigned seed, Forest::Ranks ranks) {
  Forest f(seed % 2 == 0 ? hydro::test::rotated_pair(hydro::test::cube_rotations()[seed / 2 % 24], 2)
                         : hydro::test::quarter_disc(2, 3),
           ranks);
  f.refine(random_levels(seed, 2));
  f.balance();
  if (ranks == Forest::Ranks::All) f.partition();
  ForestMesh topology = f.mesh();
  Mesh m = std::move(topology.mesh);
  topology.mesh = Mesh{};
  std::vector<char> boundary(m.num_nodes(), 0);
  for (Index face = 0; face < m.num_faces(); ++face) {
    if (m.face_boundary[face] == hydro::mesh::kInteriorFace) continue;
    for (const Index p : m.face_nodes_of(face)) boundary[p] = 1;
  }
  std::vector<hydro::mesh::Vec3> x(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) {
    x[p] = {m.node_x[p], m.node_y[p], m.node_z[p]};
    if (boundary[p] || !m.internal_node(p)) continue;
    const unsigned h = hash_of(seed + 7u, x[p][0], x[p][1], x[p][2]);
    x[p][0] += 0.01 * (static_cast<double>(h % 1000u) / 500.0 - 1.0);
    x[p][1] += 0.01 * (static_cast<double>((h / 1000u) % 1000u) / 500.0 - 1.0);
    x[p][2] += 0.005 * std::sin(3.0 * x[p][0] + x[p][1]);
  }
  hydro::mesh::sync_external_nodes(m, x);
  for (Index p = 0; p < m.num_nodes(); ++p) {
    m.node_x[p] = x[p][0];
    m.node_y[p] = x[p][1];
    m.node_z[p] = x[p][2];
  }
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
    hydro::lagrangian::Vec3 at = {0.0, 0.0, 0.0};
    const auto nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      for (int d = 0; d < 3; ++d) at[d] += x[p][d] / nodes.size();
    }
    rho[c] = 1.0 + 0.4 * std::sin(1.3 * at[0] + 2.0 * at[1]);
    vx[c] = 0.3 * std::cos(at[0] - at[2]);
    vy[c] = -0.2 * std::sin(2.0 * at[1]);
    vz[c] = 0.1 * at[0];
    eps[c] = 2.0 + std::cos(0.9 * at[0] + 4.0 * at[2]);
  }
  std::vector<hydro::lagrangian::Vec3> velocity(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) {
    velocity[p] = {0.5 + 2.0 * x[p][0] - x[p][1], 0.3 * x[p][2] - 0.7,
                   x[p][0] + x[p][1] + x[p][2]};
  }
  return {std::move(f), std::move(topology),
          hydro::lagrangian::make_state(std::move(m), rho, vx, vy, vz, eps), std::move(velocity)};
}

// amr::regrid of part on the ranks, then amr::repartition, against whole's
// regrid on this rank alone, each by random_flags(seed): the same error
// (then none), or the same stats (returned) and, gathered in global order,
// every cell's octant and state and every node's position and velocity, bit
// for bit.
std::optional<hydro::amr::RegridStats> compare_regrid(Built& whole, Built& part, unsigned seed,
                                                      const hydro::bc::BoundarySet& walls) {
  std::string whole_error, part_error;
  hydro::amr::RegridStats ws, ps;
  try {
    ws = hydro::amr::regrid(whole.forest, whole.topology, whole.state, whole.velocity,
                            random_flags(seed, whole.topology, whole.state.mesh.owned_cells()),
                            walls, 2);
  } catch (const std::exception& e) {
    whole_error = e.what();
  }
  try {
    ps = hydro::amr::regrid(part.forest, part.topology, part.state, part.velocity,
                            random_flags(seed, part.topology, part.state.mesh.owned_cells()),
                            walls, 2);
    if (ps.refined > 0 || ps.coarsened > 0) {
      hydro::amr::repartition(part.forest, part.topology, part.state, part.velocity);
    }
  } catch (const std::exception& e) {
    part_error = e.what();
  }
  CHECK(part_error == whole_error);
  if (!whole_error.empty()) return std::nullopt;
  CHECK(ps.refined == ws.refined);
  CHECK(ps.coarsened == ws.coarsened);
  CHECK(ps.refused == ws.refused);
  CHECK(ps.held == ws.held);
  CHECK(ps.first_order == ws.first_order);
  CHECK(ps.moved_nodes == ws.moved_nodes);
  CHECK(ps.ale_substeps == ws.ale_substeps);
  // This rank's cells and owned nodes, gathered in global order.
  const Mesh& m = part.state.mesh;
  const Mesh& w = whole.state.mesh;
  std::vector<std::array<double, 9>> cells;
  for (const Index c : m.owned_cells()) {
    const LatticePoint& o = part.topology.cell_origin[c];
    cells.push_back({static_cast<double>(o[0]), static_cast<double>(o[1]),
                     static_cast<double>(o[2]), static_cast<double>(part.topology.cell_level[c]),
                     part.state.mass[c], part.state.vel_x[c], part.state.vel_y[c],
                     part.state.vel_z[c], part.state.total_energy[c]});
  }
  std::vector<std::array<double, 6>> nodes;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (!m.owns_node(p)) continue;
    nodes.push_back({m.node_x[p], m.node_y[p], m.node_z[p], part.velocity[p][0],
                     part.velocity[p][1], part.velocity[p][2]});
  }
  const auto all_cells = sync::all_gather(cells);
  const auto all_nodes = sync::all_gather(nodes);
  long wrong = static_cast<long>(all_cells.size()) != w.num_cells() ||
               static_cast<long>(all_nodes.size()) != w.num_nodes();
  for (Index c = 0; wrong == 0 && c < w.num_cells(); ++c) {
    const LatticePoint& o = whole.topology.cell_origin[c];
    const std::array<double, 9> expected = {
        static_cast<double>(o[0]), static_cast<double>(o[1]), static_cast<double>(o[2]),
        static_cast<double>(whole.topology.cell_level[c]), whole.state.mass[c],
        whole.state.vel_x[c], whole.state.vel_y[c], whole.state.vel_z[c],
        whole.state.total_energy[c]};
    wrong += std::memcmp(all_cells[c].data(), expected.data(), sizeof expected) != 0;
  }
  for (Index p = 0; wrong == 0 && p < w.num_nodes(); ++p) {
    const std::array<double, 6> expected = {w.node_x[p], w.node_y[p], w.node_z[p],
                                            whole.velocity[p][0], whole.velocity[p][1],
                                            whole.velocity[p][2]};
    wrong += std::memcmp(all_nodes[p].data(), expected.data(), sizeof expected) != 0;
  }
  CHECK(wrong == 0);
  return ws;
}

}  // namespace

TEST_CASE("partition: a regrid and repartition on several ranks are one rank's regrid",
          "[mpi]") {
  // amr::regrid on the ranks' meshes, then amr::repartition, against the same
  // regrid of the whole forest on each rank alone: the stats, every cell's
  // octant and state and every node's position and velocity, bit for bit, or
  // the same error. Random forests, distortions and flags (whole families
  // coarsened), second-order remap, node velocities; the larger distortions
  // leave cells non-star (held regrids, their rings crossing ranks) or fail
  // the regrid.
  const hydro::bc::BoundarySet walls = {
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry};
  long held = 0, errors = 0, regrids = 0;
  for (unsigned seed = 1; seed <= 60; ++seed) {
    INFO("seed " << seed << " on " << sync::size() << " ranks");
    Built whole = build_random(seed, Forest::Ranks::ThisRank);
    Built part = build_random(seed, Forest::Ranks::All);
    const std::optional<hydro::amr::RegridStats> stats = compare_regrid(whole, part, seed, walls);
    if (!stats) {
      ++errors;
      continue;
    }
    ++regrids;
    held += stats->held > 0;
  }
  // The cases reach held regrids, and regrids that fail alike on every
  // rank count (refusals: the next test).
  CHECK(held > 0);
  CHECK(errors > 0);
  CHECK(regrids > 0);
}

TEST_CASE("partition: a regrid of a forest of blocks on several ranks is one rank's",
          "[mpi]") {
  // Task 47: as above on forests of blocks (build_blocks), the glued cubes
  // in every rotation and the quarter disc: cells refined and coarsened, and
  // nodes moved and placed, across the blocks' sides on whichever ranks hold
  // them, bit for bit against the whole forest's regrid.
  const hydro::bc::BoundarySet walls = {
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry};
  long refined = 0, coarsened = 0, moved = 0;
  for (unsigned seed = 1; seed <= 48; ++seed) {
    INFO("seed " << seed << " on " << sync::size() << " ranks");
    Built whole = build_blocks(seed, Forest::Ranks::ThisRank);
    Built part = build_blocks(seed, Forest::Ranks::All);
    const std::optional<hydro::amr::RegridStats> stats = compare_regrid(whole, part, seed, walls);
    REQUIRE(stats);
    refined += stats->refined;
    coarsened += stats->coarsened;
    moved += stats->moved_nodes;
  }
  CHECK(refined > 0);
  CHECK(coarsened > 0);
  CHECK(moved > 0);
}

TEST_CASE("partition: a refused coarsening on several ranks is one rank's", "[mpi]") {
  // Bricks of 2 to 4 trees along an arc, each tree spanning 200 degrees and
  // refined once: every family's straight coarse cell would be inverted
  // (amr: "a coarsening that would tangle is refused"), and the families
  // asked to coarsen are refused, on whichever rank holds them; Alg. 2's
  // moves may tangle a neighbor of another rank, which reports the family.
  // The regrid and repartition against the whole forest's, bit for bit.
  constexpr double kPi = 3.14159265358979323846;
  const hydro::bc::BoundarySet walls = {
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry,
      hydro::bc::BoundaryType::Symmetry, hydro::bc::BoundaryType::Symmetry};
  long refused = 0;
  for (int trees = 2; trees <= 4; ++trees) {
    for (unsigned pattern = 0; pattern < 4; ++pattern) {
      INFO(trees << " trees, pattern " << pattern << ", on " << sync::size() << " ranks");
      hydro::mesh::StructuredMeshSpec arc;
      arc.nx = trees;
      arc.x_max = trees;
      const auto make = [&](Forest::Ranks ranks) {
        Forest f(trees, 1, 1, ranks);
        f.refine(arc, [](const hydro::mesh::Vec3&) { return 1; });
        f.balance();
        if (ranks == Forest::Ranks::All) f.partition();
        ForestMesh t = f.mesh(arc);
        Mesh m = std::move(t.mesh);
        t.mesh = Mesh{};
        for (Index p = 0; p < m.num_nodes(); ++p) {
          // x the radius from 1, one tree per unit; y the angle, 200 degrees.
          const double r = 1.0 + m.node_x[p];
          const double theta = 200.0 * kPi / 180.0 * m.node_y[p];
          m.node_x[p] = r * std::cos(theta);
          m.node_y[p] = r * std::sin(theta);
          m.node_z[p] *= 0.5;
        }
        const auto n = static_cast<std::size_t>(m.num_cells());
        std::vector<double> rho(n), v(n, 0.0), eps(n);
        for (Index c = 0; c < m.num_cells(); ++c) {
          rho[c] = 1.0 + 0.1 * static_cast<double>(m.global_cell(c) % 7);
          eps[c] = 2.0 + 0.05 * static_cast<double>(m.global_cell(c) % 3);
        }
        Built b{std::move(f), std::move(t), hydro::lagrangian::make_state(std::move(m), rho, v, v, v, eps),
                {}};
        return b;
      };
      Built whole = make(Forest::Ranks::ThisRank);
      Built part = make(Forest::Ranks::All);
      // Coarsen the families of the trees the pattern's bits name.
      const auto flags = [&](const Built& b) {
        std::vector<int> f;
        for (const Index c : b.state.mesh.owned_cells()) {
          const auto tree_x = static_cast<unsigned>(b.topology.cell_origin[c][0] >> 30);
          f.push_back(((pattern + 1u) >> (tree_x % 2u)) & 1u ? -1 : 0);
        }
        return f;
      };
      std::string whole_error, part_error;
      hydro::amr::RegridStats ws, ps;
      try {
        ws = hydro::amr::regrid(whole.forest, whole.topology, whole.state, whole.velocity,
                                flags(whole), walls, 1);
      } catch (const std::exception& e) {
        whole_error = e.what();
      }
      try {
        ps = hydro::amr::regrid(part.forest, part.topology, part.state, part.velocity,
                                flags(part), walls, 1);
        if (ps.refined > 0 || ps.coarsened > 0) {
          hydro::amr::repartition(part.forest, part.topology, part.state, part.velocity);
        }
      } catch (const std::exception& e) {
        part_error = e.what();
      }
      CHECK(part_error == whole_error);
      if (!whole_error.empty()) continue;
      refused += ws.refused;
      CHECK(ps.refused == ws.refused);
      CHECK(ps.coarsened == ws.coarsened);
      CHECK(ps.held == ws.held);
      CHECK(part.forest.num_leaves() == whole.forest.num_leaves());
      std::vector<std::array<double, 2>> mine;
      for (const Index c : part.state.mesh.owned_cells()) {
        mine.push_back({part.state.mass[c], part.state.total_energy[c]});
      }
      const auto all = sync::all_gather(mine);
      long wrong = static_cast<long>(all.size()) != whole.state.mesh.num_cells();
      for (Index c = 0; wrong == 0 && c < whole.state.mesh.num_cells(); ++c) {
        wrong += all[c][0] != whole.state.mass[c] || all[c][1] != whole.state.total_energy[c];
      }
      CHECK(wrong == 0);
    }
  }
  CHECK(refused > 0);
}
