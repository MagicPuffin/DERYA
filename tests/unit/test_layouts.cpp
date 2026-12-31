// The v0.5 meshes (Task 48; forest/layouts.hpp, decisions.md "v0.5 setups"):
// the paper's eighth sphere (Sec. 6.4, Fig. 3) and Georges' eighth shell
// (thesis Sec. 3.6) as forests of blocks.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include "bc.hpp"
#include "eos.hpp"
#include "forest.hpp"
#include "hydro.hpp"
#include "layouts.hpp"
#include "mesh.hpp"
#include "mesh_checks.hpp"
#include "scheme.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::eos::IdealGasEOS;
using hydro::forest::BlockLayout;
using hydro::forest::Forest;
using hydro::forest::ForestMesh;
using hydro::forest::eighth_shell;
using hydro::forest::eighth_sphere;
using hydro::forest::make_forest;
using hydro::lagrangian::FaceVectors;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::Limiter;
using hydro::lagrangian::Scheme;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::cell_volume;
using hydro::lagrangian::make_state;
using hydro::lagrangian::scheme_step;
using hydro::mesh::Index;
using hydro::mesh::Mesh;

namespace {

constexpr double kPi = 3.14159265358979323846;
// Sedov's sphere (paper Sec. 6.4) and Kidder's shell (thesis Sec. 3.6).
constexpr double kRadius = 1.2;
constexpr double kShellInner = 0.9, kShellOuter = 1.0;

ForestMesh sphere_mesh(int cells) { return make_forest(eighth_sphere(kRadius, cells)).mesh(); }
ForestMesh shell_mesh(int cells) {
  return make_forest(eighth_shell(kShellInner, kShellOuter, cells)).mesh();
}

Vec3 position(const Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }

double norm(const Vec3& x) { return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); }

double total_volume(const Mesh& m) {
  const auto faces = cell_face_vectors(m);
  double v = 0.0;
  for (Index c = 0; c < m.num_cells(); ++c) v += cell_volume(m, c, faces);
  return v;
}

// Each boundary face's nodes on its tag's surface: the planes exactly, the
// spheres (outer, inner) to round-off. Returns the faces per tag.
std::array<Index, 6> check_tags(const Mesh& m, double outer, double inner) {
  std::array<Index, 6> per_tag{};
  for (Index f = 0; f < m.num_faces(); ++f) {
    const int tag = m.face_boundary[f];
    if (tag == hydro::mesh::kInteriorFace) continue;
    ++per_tag[tag];
    INFO("face " << f << ", tag " << tag);
    for (const Index p : m.face_nodes_of(f)) {
      const Vec3 x = position(m, p);
      if (tag == hydro::forest::kPlaneX) CHECK(x[0] == 0.0);
      if (tag == hydro::forest::kPlaneY) CHECK(x[1] == 0.0);
      if (tag == hydro::forest::kPlaneZ) CHECK(x[2] == 0.0);
      if (tag == hydro::forest::kOuter) CHECK_THAT(norm(x), WithinRel(outer, 1e-15));
      if (tag == hydro::forest::kInner) CHECK_THAT(norm(x), WithinRel(inner, 1e-15));
    }
  }
  return per_tag;
}

HydroState uniform_state(Mesh m, double rho, double eps) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  return make_state(std::move(m), std::vector<double>(n, rho), std::vector<double>(n, 0.0),
                    std::vector<double>(n, 0.0), std::vector<double>(n, 0.0),
                    std::vector<double>(n, eps));
}

// cell_face_vectors' entries of cell c alone, from the current node
// positions (the others left as they are): what its volume and corner
// vectors read.
void update_face_vectors(const Mesh& m, Index c, FaceVectors& faces) {
  for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
    const Index f = m.cell_faces[j];
    const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
    const std::vector<Vec3> v = hydro::mesh::face_area_vectors(m, f);
    const hydro::mesh::IndexRange fn = m.face_nodes_of(f);
    for (const Index e : m.cell_face_corners_of(j)) {
      const Index p = m.cell_nodes[m.cell_face_corners[e]];
      Index k = 0;
      while (fn[k] != p) ++k;
      for (int d = 0; d < 3; ++d) faces[e][d] = sign * v[k][d];
    }
  }
}

// The six permutations of (x, y, z): the image of x is (x[p[0]], x[p[1]],
// x[p[2]]).
constexpr std::array<std::array<int, 3>, 6> kPermutations = {
    {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}}};

}  // namespace

TEST_CASE("layouts: the eighth sphere's blocks, levels and cells", "[layouts]") {
  for (int k = 0; k < 3; ++k) {
    const int cells = 20 << k;
    INFO(cells << " cells along a radius");
    const Forest f = make_forest(eighth_sphere(kRadius, cells));
    CHECK(f.num_blocks() == 4);
    CHECK(f.num_trees() == 16);
    CHECK(f.is_balanced());
    // The cube and the first layer at level k, then the layers at k + 1,
    // k + 2 (two) and k + 3: 1948 8^k cells.
    const std::int64_t scale = std::int64_t{1} << (3 * k);
    std::vector<std::int64_t> levels(static_cast<std::size_t>(k), 0);
    for (const std::int64_t n : {4, 24, 384, 1536}) levels.push_back(n * scale);
    CHECK(f.leaves_per_level() == levels);
    CHECK(f.num_leaves() == 1948 * scale);
  }
}

TEST_CASE("layouts: the eighth shell's blocks and cells", "[layouts]") {
  for (const int n : {1, 2, 3, 4, 10}) {
    INFO(n << " cells along a radius");
    const Forest f = make_forest(eighth_shell(kShellInner, kShellOuter, n));
    CHECK(f.num_blocks() == 3);
    CHECK(f.is_balanced());
    CHECK(f.num_leaves() == 12 * n * n * n);
  }
  // 10: 5 x 10 x 10 trees per sector at level 1.
  const Forest ten = make_forest(eighth_shell(kShellInner, kShellOuter, 10));
  CHECK(ten.num_trees() == 1500);
  CHECK(ten.leaves_per_level() == std::vector<std::int64_t>{0, 12000});
}

TEST_CASE("layouts: the meshes are valid, their sides tagged on their surfaces", "[layouts]") {
  SECTION("the eighth sphere, 20 x 64") {
    const Mesh m = sphere_mesh(20).mesh;
    hydro::test::check_face_consistency(m);
    hydro::test::check_closed_cells(m);
    const auto faces = cell_face_vectors(m);
    for (Index c = 0; c < m.num_cells(); ++c) CHECK(cell_volume(m, c, faces) > 0.0);
    // Each plane: the cube's side and two sectors' (1 + 4 + 16 + 16 + 64
    // cells each); the sphere: 8 x 8 cells per sector.
    CHECK(check_tags(m, kRadius, 0.0) == std::array<Index, 6>{203, 192, 203, 0, 203, 0});
  }
  SECTION("the eighth shell, n = 3") {
    const Mesh m = shell_mesh(3).mesh;
    hydro::test::check_face_consistency(m);
    hydro::test::check_closed_cells(m);
    const auto faces = cell_face_vectors(m);
    for (Index c = 0; c < m.num_cells(); ++c) CHECK(cell_volume(m, c, faces) > 0.0);
    // Each plane two sectors' n x 2n sides, each sphere 3 (2n)^2 faces.
    CHECK(check_tags(m, kShellOuter, kShellInner) == std::array<Index, 6>{36, 108, 36, 108, 36, 0});
  }
}

TEST_CASE("layouts: the volumes converge at second order", "[layouts]") {
  // The planes are exact and the spheres' faces bilinear between nodes on
  // them, so a mesh's volume is the exact one less what the facets cut off:
  // O(h^2), and on each sphere r^3 times a function of its nodes'
  // directions alone. The eighth sphere at 20 2^k and the shell at n = 4
  // 2^k have the same equiangular directions on their spheres (64 2^k cells
  // per great circle), so the same relative deficit: on the shell the outer
  // sphere's r_outer^3 g and the inner's r_inner^3 g (its facets add volume)
  // are (r_outer^3 - r_inner^3) g. Measured: 4.21e-3, 1.06e-3, 2.64e-4 at
  // 20, 40, 80, ratios 3.993 and 3.998; the shell's n = 2, 3.972.
  const double sphere_exact = kPi * kRadius * kRadius * kRadius / 6.0;
  const double shell_exact = kPi / 6.0 * (kShellOuter * kShellOuter * kShellOuter -
                                          kShellInner * kShellInner * kShellInner);
  std::vector<double> sphere, shell;  // relative deficits
  for (const int cells : {20, 40, 80}) {
    sphere.push_back(1.0 - total_volume(sphere_mesh(cells).mesh) / sphere_exact);
  }
  for (const int n : {2, 4, 8, 16}) {
    shell.push_back(1.0 - total_volume(shell_mesh(n).mesh) / shell_exact);
  }
  for (std::size_t i = 0; i < shell.size(); ++i) {
    INFO("the shell at n = " << (2 << i) << ": " << shell[i]);
    CHECK(shell[i] > 0.0);
    if (i > 0) CHECK_THAT(shell[i - 1] / shell[i], WithinAbs(4.0, 0.05));
  }
  for (std::size_t i = 0; i < sphere.size(); ++i) {
    INFO("the eighth sphere at " << (20 << i) << ": " << sphere[i]);
    if (i > 0) CHECK_THAT(sphere[i - 1] / sphere[i], WithinAbs(4.0, 0.01));
    CHECK_THAT(sphere[i], WithinRel(shell[i + 1], 1e-9));
  }
  CHECK_THAT(sphere[0], WithinRel(4.21346e-3, 1e-5));
}

TEST_CASE("layouts: the six permutations of x, y, z map the meshes onto themselves",
          "[layouts]") {
  // Every node onto a node, bit for bit (the sectors share one formula,
  // symmetric in their two angular coordinates); so every cell's nodes onto
  // a cell's and every face's onto a face's, a boundary face's onto one
  // tagged with its plane's image.
  const auto check = [](const ForestMesh& fm) {
    const Mesh& m = fm.mesh;
    std::map<Vec3, Index> node_at;
    for (Index p = 0; p < m.num_nodes(); ++p) node_at.emplace(position(m, p), p);
    REQUIRE(static_cast<Index>(node_at.size()) == m.num_nodes());
    const auto sorted = [](std::vector<Index> v) {
      std::sort(v.begin(), v.end());
      return v;
    };
    std::set<std::vector<Index>> cells;
    for (Index c = 0; c < m.num_cells(); ++c) {
      const auto nodes = m.cell_nodes_of(c);
      cells.insert(sorted({nodes.begin(), nodes.end()}));
    }
    std::map<std::vector<Index>, int> face_tag;
    for (Index f = 0; f < m.num_faces(); ++f) {
      const auto nodes = m.face_nodes_of(f);
      face_tag.emplace(sorted({nodes.begin(), nodes.end()}), m.face_boundary[f]);
    }
    for (const auto& perm : kPermutations) {
      INFO("permutation " << perm[0] << perm[1] << perm[2]);
      std::vector<Index> image(static_cast<std::size_t>(m.num_nodes()), -1);
      Index missing = 0;
      for (Index p = 0; p < m.num_nodes(); ++p) {
        const Vec3 x = position(m, p);
        const auto it = node_at.find({x[perm[0]], x[perm[1]], x[perm[2]]});
        if (it == node_at.end()) {
          ++missing;
        } else {
          image[p] = it->second;
        }
      }
      REQUIRE(missing == 0);
      // The plane of axis a goes to that of the axis d with perm[d] = a.
      std::array<int, 6> tag = {0, 1, 2, 3, 4, 5};
      constexpr std::array<int, 3> kPlane = {hydro::forest::kPlaneX, hydro::forest::kPlaneY,
                                             hydro::forest::kPlaneZ};
      for (int d = 0; d < 3; ++d) tag[kPlane[perm[d]]] = kPlane[d];
      Index cells_missing = 0, faces_missing = 0, tags_wrong = 0;
      for (Index c = 0; c < m.num_cells(); ++c) {
        std::vector<Index> v;
        for (const Index p : m.cell_nodes_of(c)) v.push_back(image[p]);
        cells_missing += cells.count(sorted(v)) == 0;
      }
      for (Index f = 0; f < m.num_faces(); ++f) {
        std::vector<Index> v;
        for (const Index p : m.face_nodes_of(f)) v.push_back(image[p]);
        const auto it = face_tag.find(sorted(v));
        if (it == face_tag.end()) {
          ++faces_missing;
          continue;
        }
        const int b = m.face_boundary[f];
        tags_wrong += it->second != (b == hydro::mesh::kInteriorFace ? b : tag[b]);
      }
      CHECK(cells_missing == 0);
      CHECK(faces_missing == 0);
      CHECK(tags_wrong == 0);
    }
  };
  for (const int cells : {20, 40}) {
    INFO("the eighth sphere, " << cells << " cells along a radius");
    check(sphere_mesh(cells));
  }
  for (const int n : {2, 3}) {
    INFO("the eighth shell, n = " << n);
    check(shell_mesh(n));
  }
}

TEST_CASE("layouts: 3 cells around an edge only along the junction", "[layouts]") {
  // Cells around each segment between two consecutive nodes of a face: the
  // faces that have it, off the boundary. 4 everywhere but on the ray x = y
  // = z, where the sectors meet, and on the eighth sphere along the cube's
  // edges at its corner (a, a, a), where the cube and two sectors do: 3.
  // (A segment inside a side split against four finer cells, both its ends
  // hanging, has 3 faces too, two of them that side's: left out.)
  const auto count = [](const ForestMesh& fm, double a) {
    const Mesh& m = fm.mesh;
    std::map<std::pair<Index, Index>, std::pair<int, bool>> faces;  // count, on the boundary
    for (Index f = 0; f < m.num_faces(); ++f) {
      const auto nodes = m.face_nodes_of(f);
      for (Index i = 0; i < nodes.size(); ++i) {
        const Index p = nodes[i], q = nodes[(i + 1) % nodes.size()];
        auto& entry = faces[{std::min(p, q), std::max(p, q)}];
        ++entry.first;
        entry.second = entry.second || m.face_boundary[f] != hydro::mesh::kInteriorFace;
      }
    }
    const double tol = 1e-12;
    const auto junction = [&](const Vec3& x) {
      if (std::abs(x[0] - x[1]) < tol && std::abs(x[1] - x[2]) < tol) return true;
      int at_a = 0;
      for (int d = 0; d < 3; ++d) at_a += std::abs(x[d] - a) < tol;
      return a > 0.0 && at_a >= 2 && std::max({x[0], x[1], x[2]}) < a + tol;
    };
    Index three = 0, wrong = 0;
    for (const auto& [segment, entry] : faces) {
      if (entry.second) continue;
      if (fm.node_hanging[segment.first] && fm.node_hanging[segment.second]) continue;
      const bool on_junction = junction(position(m, segment.first)) &&
                               junction(position(m, segment.second));
      three += entry.first == 3;
      wrong += entry.first != (on_junction ? 3 : 4);
    }
    CHECK(wrong == 0);
    return three;
  };
  // The ray's 19 2^k segments and the cube's 3 edges' 2^k each.
  CHECK(count(sphere_mesh(20), kRadius / 20.0) == 22);
  CHECK(count(sphere_mesh(40), kRadius / 20.0) == 44);
  // The ray's n segments.
  CHECK(count(shell_mesh(3), 0.0) == 3);
  CHECK(count(shell_mesh(4), 0.0) == 4);
}

TEST_CASE("layouts: a uniform state at rest stays at rest, both orders", "[layouts]") {
  // Walls on the planes, the gas's pressure on the spheres: at every node,
  // the junction's and the hanging nodes between layers included, the forces
  // sum to zero, so nothing moves. Measured: speeds at most 1.2e-16, the
  // energies and node positions unchanged bit for bit.
  const IdealGasEOS eos(1.4);
  const double rho = 1.0, eps = 2.5, pressure = 0.4 * rho * eps;
  BoundarySet bcs = {BoundaryType::Symmetry, BoundaryType::Symmetry, BoundaryType::Symmetry,
                     BoundaryType::Symmetry, BoundaryType::Symmetry, BoundaryType::Symmetry};
  bcs[hydro::forest::kOuter] = hydro::bc::pressure_boundary(pressure);
  bcs[hydro::forest::kInner] = hydro::bc::pressure_boundary(pressure);
  for (const bool shell : {false, true}) {
    for (const int order : {1, 2}) {
      INFO((shell ? "the eighth shell, n = 3" : "the eighth sphere, 20 x 64") << ", order "
                                                                               << order);
      HydroState s = uniform_state((shell ? shell_mesh(3) : sphere_mesh(20)).mesh, rho, eps);
      const Mesh initial = s.mesh;
      std::vector<Vec3> previous;
      for (int step = 0; step < 10; ++step) {
        previous = scheme_step(s, bcs, eos, 0.0, 0.002, Scheme{order, Limiter::SpV}, {}, previous);
      }
      double speed = 0.0, energy = 0.0, moved = 0.0;
      for (Index c = 0; c < s.mesh.num_cells(); ++c) {
        speed = std::max(speed, std::hypot(s.vel_x[c], s.vel_y[c], s.vel_z[c]));
        energy = std::max(energy, std::abs(s.total_energy[c] - eps));
      }
      for (Index p = 0; p < s.mesh.num_nodes(); ++p) {
        const Vec3 a = position(s.mesh, p), b = position(initial, p);
        moved = std::max(moved, std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]));
      }
      CHECK(speed < 1e-14);
      CHECK(energy < 1e-13);
      CHECK(moved < 1e-15);
    }
  }
}

TEST_CASE("layouts: n_cp = dV_c/dx_p at every corner (GCL)", "[layouts]") {
  // Every cell: the cube, the junction's, the blend's warped faces, the
  // layers' hanging nodes. The corner vector is the gradient of the cell's
  // volume with respect to the node's position, so the volume a step's node
  // motion sweeps is the one the cell update sees. Measured (central
  // differences, h = 1e-6): 8.0e-13 on the eighth sphere (63 cells with
  // hanging nodes), 3.0e-13 on the shell.
  for (const bool shell : {false, true}) {
    INFO((shell ? "the eighth shell, n = 3" : "the eighth sphere, 20 x 64"));
    Mesh m = (shell ? shell_mesh(3) : sphere_mesh(20)).mesh;
    FaceVectors faces = cell_face_vectors(m);
    const double h = 1e-6;
    double worst = 0.0;
    Index hanging = 0;
    for (Index c = 0; c < m.num_cells(); ++c) {
      const auto nodes = m.cell_nodes_of(c);
      const auto n = hydro::lagrangian::corner_vectors(m, c, faces);
      for (Index k = 0; k < nodes.size(); ++k) {
        std::vector<double>* coord[3] = {&m.node_x, &m.node_y, &m.node_z};
        for (int d = 0; d < 3; ++d) {
          double& x = (*coord[d])[nodes[k]];
          const double x0 = x;
          x = x0 + h;
          update_face_vectors(m, c, faces);
          const double v_plus = cell_volume(m, c, faces);
          x = x0 - h;
          update_face_vectors(m, c, faces);
          const double v_minus = cell_volume(m, c, faces);
          x = x0;
          update_face_vectors(m, c, faces);
          worst = std::max(worst, std::abs(n[k][d] - (v_plus - v_minus) / (2.0 * h)));
        }
      }
      hanging += nodes.size() > 8;
    }
    CHECK(worst < 1e-9);
    CHECK((shell || hanging > 0));
  }
}

TEST_CASE("layouts: what is not a layout throws", "[layouts]") {
  CHECK_THROWS_AS(eighth_sphere(0.0, 20), std::invalid_argument);
  CHECK_THROWS_AS(eighth_sphere(1.2, 30), std::invalid_argument);
  CHECK_THROWS_AS(eighth_sphere(1.2, 10), std::invalid_argument);
  CHECK_THROWS_AS(eighth_sphere(1.2, std::numeric_limits<int>::max()), std::invalid_argument);
  CHECK_THROWS_AS(eighth_shell(0.0, 1.0, 2), std::invalid_argument);
  CHECK_THROWS_AS(eighth_shell(1.0, 1.0, 2), std::invalid_argument);
  CHECK_THROWS_AS(eighth_shell(0.9, 1.0, 0), std::invalid_argument);
  Forest f(2, 1, 1);
  CHECK_THROWS_AS(f.refine_trees({1}), std::invalid_argument);
  CHECK_THROWS_AS(f.refine_trees({1, hydro::forest::kMaxLevel + 1}), std::out_of_range);
}
