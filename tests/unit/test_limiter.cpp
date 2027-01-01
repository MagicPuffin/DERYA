#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "gradients.hpp"
#include "hydro.hpp"
#include "limiter.hpp"
#include "mesh.hpp"
#include "walls.hpp"

using Catch::Matchers::WithinAbs;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::bc::Mat3;
using hydro::bc::pressure_boundary;
using hydro::lagrangian::FaceCornerValues;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::barth_jespersen;
using hydro::lagrangian::cell_centers;
using hydro::lagrangian::node_neighborhoods;
using hydro::lagrangian::pressure_limiters;
using hydro::lagrangian::velocity_limiters;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::StructuredMeshSpec;
using hydro::mesh::generate_structured_mesh;

namespace {

Mesh structured(Index nx, Index ny, Index nz) {
  StructuredMeshSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = nz;
  return generate_structured_mesh(spec);
}

// Velocity components of V_c = f(x_c) per cell.
template <class F>
void cell_velocities(const Mesh& m, F f, std::vector<double>& vx,
                     std::vector<double>& vy, std::vector<double>& vz) {
  const auto xc = cell_centers(m);
  vx.resize(m.num_cells());
  vy.resize(m.num_cells());
  vz.resize(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) {
    const Vec3 v = f(xc[c]);
    vx[c] = v[0];
    vy[c] = v[1];
    vz[c] = v[2];
  }
}

}  // namespace

TEST_CASE("barth_jespersen: Eq. 8 by hand", "[limiter]") {
  // Controls span [1, 4] around d = 2: room 2 above, 1 below.
  const std::vector<double> a = {2.0, 1.0, 4.0};
  CHECK(barth_jespersen(a, {2.5, 1.5, 3.9, 1.1}, 2.0) == 1.0);  // inside
  CHECK_THAT(barth_jespersen(a, {5.0}, 2.0), WithinAbs(2.0 / 3.0, 1e-15));  // above
  CHECK_THAT(barth_jespersen(a, {0.0}, 2.0), WithinAbs(0.5, 1e-15));  // below
  CHECK_THAT(barth_jespersen(a, {5.0, 0.0, 2.5}, 2.0), WithinAbs(0.5, 1e-15));
  CHECK(barth_jespersen(a, {2.0, 2.0}, 2.0) == 1.0);  // b_j = d
  CHECK(barth_jespersen(a, {}, 2.0) == 1.0);
  // d at the top of the range: anything above it is cut to zero.
  CHECK(barth_jespersen({1.0, 3.0}, {3.5, 2.0}, 3.0) == 0.0);
}

TEST_CASE("node_neighborhoods: cells sharing a node, c included", "[limiter]") {
  const Mesh m = structured(3, 3, 1);
  const auto nbr = node_neighborhoods(m);
  const auto cells = [&](Index c) { return std::vector<Index>(nbr[c].begin(), nbr[c].end()); };
  REQUIRE(nbr.size() == 9);
  CHECK(cells(4) == std::vector<Index>{0, 1, 2, 3, 4, 5, 6, 7, 8});
  CHECK(cells(0) == std::vector<Index>{0, 1, 3, 4});
  CHECK(cells(1) == std::vector<Index>{0, 1, 2, 3, 4, 5});

  // 3D: the centre cell of a 3x3x3 block touches all 27.
  const auto nbr3 = node_neighborhoods(structured(3, 3, 3));
  CHECK(nbr3[13].size() == 27);
  CHECK(nbr3[0].size() == 8);
}

TEST_CASE("limiters: a linear field away from boundaries gives chi = 1",
          "[limiter]") {
  // Uniform 5x5x5 mesh; the centre 3x3x3 cells have a full neighborhood.
  const Mesh m = structured(5, 5, 5);
  const auto xc = cell_centers(m);
  const Vec3 a = {0.7, -1.3, 2.1};
  const Mat3 A = {{{1.0, -0.5, 0.25}, {2.0, 0.3, -1.1}, {-0.4, 0.9, 1.7}}};
  const Vec3 b = {0.2, -0.6, 1.5};

  std::vector<double> P(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) {
    P[c] = 4.0 + a[0] * xc[c][0] + a[1] * xc[c][1] + a[2] * xc[c][2];
  }
  std::vector<double> vx, vy, vz;
  cell_velocities(m, [&](const Vec3& x) {
    Vec3 v;
    for (int i = 0; i < 3; ++i) v[i] = b[i] + A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return v;
  }, vx, vy, vz);
  const std::vector<Vec3> grad_p(m.num_cells(), a);
  const std::vector<Mat3> grad_v(m.num_cells(), A);

  const auto chi_p = pressure_limiters(m, P, grad_p);
  const auto chi_v = velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  for (Index k = 1; k < 4; ++k) {
    for (Index j = 1; j < 4; ++j) {
      for (Index i = 1; i < 4; ++i) {
        const Index c = k * 25 + j * 5 + i;
        INFO("cell " << c);
        CHECK_THAT(chi_p[c], WithinAbs(1.0, 1e-12));
        CHECK_THAT(chi_v[c], WithinAbs(1.0, 1e-12));
      }
    }
  }
}

TEST_CASE("pressure_limiters: a local extremum gives chi = 0", "[limiter]") {
  const Mesh m = structured(3, 3, 1);
  std::vector<double> P(9, 1.0);
  P[4] = 2.0;  // centre cell is a maximum
  std::vector<Vec3> grad_p(9, Vec3{});
  grad_p[4] = {1.0, 0.0, 0.0};
  CHECK(pressure_limiters(m, P, grad_p)[4] == 0.0);

  // A minimum too; a zero gradient needs no limiting.
  P[4] = 0.5;
  CHECK(pressure_limiters(m, P, grad_p)[4] == 0.0);
  grad_p[4] = Vec3{};
  CHECK(pressure_limiters(m, P, grad_p)[4] == 1.0);
}

TEST_CASE("limiters: a 1D field on a slab gives one chi per column",
          "[limiter]") {
  // The property SP-V is built for: a field varying in x only is limited the
  // same in every cell of a column, so the scheme stays 1D.
  StructuredMeshSpec spec;
  spec.nx = 10;
  spec.ny = 4;
  spec.y_max = 0.4;
  spec.z_max = 0.1;
  const Mesh m = generate_structured_mesh(spec);
  const auto xc = cell_centers(m);
  std::vector<double> P(m.num_cells());
  std::vector<Vec3> grad_p(m.num_cells());
  std::vector<Mat3> grad_v(m.num_cells(), Mat3{});
  for (Index c = 0; c < m.num_cells(); ++c) {
    const double x = xc[c][0];
    P[c] = 1.0 + std::sin(5.0 * x);
    grad_p[c] = {1.3 * 5.0 * std::cos(5.0 * x), 0.0, 0.0};  // over-steep
    grad_v[c][0][0] = -1.3 * 4.0 * std::sin(4.0 * x);
  }
  std::vector<double> vx, vy, vz;
  cell_velocities(m, [](const Vec3& x) {
    return Vec3{0.5 + std::cos(4.0 * x[0]), 0.0, 0.0};
  }, vx, vy, vz);

  const auto chi_p = pressure_limiters(m, P, grad_p);
  const auto chi_v = velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  bool limited_p = false, limited_v = false;
  for (Index i = 0; i < spec.nx; ++i) {
    for (Index j = 1; j < spec.ny; ++j) {
      INFO("column " << i << ", row " << j);
      CHECK(chi_p[j * spec.nx + i] == chi_p[i]);
      CHECK(chi_v[j * spec.nx + i] == chi_v[i]);
    }
    if (chi_p[i] > 0.0 && chi_p[i] < 1.0) limited_p = true;
    if (chi_v[i] > 0.0 && chi_v[i] < 1.0) limited_v = true;
  }
  CHECK(limited_p);  // the test exercises the limiter, not just chi = 1
  CHECK(limited_v);

  // No ghost cells: at x = 0 the extrapolation to the wall has no neighbor to
  // bound it, so a monotone field is cut to first order there.
  CHECK(chi_p[0] == 0.0);
}

TEST_CASE("limiters: pressure-boundary nodal values bound a boundary cell's extrapolation",
          "[limiter]") {
  // P and V linear in x on a 4x4 slab of [0,1]^2, pressure boundaries at
  // x = 0 and 1, walls elsewhere (Kidder's layout, straightened). Cell 0
  // sits in the corner x = 0, y = 0: without ghost cells its extrapolations
  // to the x = 0 nodes fall outside its neighbours' range (chi = 0, the test
  // above). The nodal values the gradient was built from (P_cfp on the
  // boundary faces, V_p at the boundary nodes) sample the same linear field,
  // so with them among the controls nothing is cut.
  StructuredMeshSpec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.z_max = 0.25;
  const Mesh m = generate_structured_mesh(spec);
  const auto xc = cell_centers(m);
  const auto p_of = [](double x) { return 2.0 + 3.0 * x; };
  const auto v_of = [](double x) { return Vec3{1.0 + 0.5 * x, 0.0, 0.0}; };

  std::vector<double> P(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) P[c] = p_of(xc[c][0]);
  std::vector<double> vx, vy, vz;
  cell_velocities(m, [&](const Vec3& x) { return v_of(x[0]); }, vx, vy, vz);
  const std::vector<Vec3> grad_p(m.num_cells(), Vec3{3.0, 0.0, 0.0});
  Mat3 A{};
  A[0][0] = 0.5;
  const std::vector<Mat3> grad_v(m.num_cells(), A);

  FaceCornerValues P_cfp(m.num_face_corners());
  for (Index e = 0; e < m.num_face_corners(); ++e) {
    P_cfp[e] = p_of(m.node_x[m.cell_nodes[m.cell_face_corners[e]]]);
  }
  std::vector<Vec3> V_p(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) V_p[p] = v_of(m.node_x[p]);

  // Outflow in x: a symmetry wall there would add mirror images (Task 49d).
  BoundarySet bcs = {BoundaryType::Outflow, BoundaryType::Outflow,
                     BoundaryType::Symmetry, BoundaryType::Symmetry,
                     BoundaryType::Symmetry, BoundaryType::Symmetry};

  // Without them, or on other boundaries only: first order at both x ones.
  CHECK(pressure_limiters(m, P, grad_p)[0] == 0.0);
  CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[0] == 0.0);
  CHECK(pressure_limiters(m, P, grad_p)[3] == 0.0);
  CHECK(pressure_limiters(m, P, grad_p, P_cfp, bcs) == pressure_limiters(m, P, grad_p));
  CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p, V_p, bcs) ==
        velocity_limiters(m, vx, vy, vz, grad_v, grad_p));

  bcs[0] = pressure_boundary(2.0);
  bcs[1] = pressure_boundary(5.0);
  const auto chi_p = pressure_limiters(m, P, grad_p, P_cfp, bcs);
  const auto chi_v = velocity_limiters(m, vx, vy, vz, grad_v, grad_p, V_p, bcs);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    CHECK_THAT(chi_p[c], WithinAbs(1.0, 1e-12));
    CHECK_THAT(chi_v[c], WithinAbs(1.0, 1e-12));
  }

  // Only the pressure faces' values count: an interior face's P_cfp far out
  // of range changes nothing, and an extremum stays an extremum.
  FaceCornerValues wild = P_cfp;
  // Cell 5's +x face (local face 1), interior.
  for (const Index e : m.cell_face_corners_of(m.cell_face_offset[5] + 1)) wild[e] = 100.0;
  CHECK(pressure_limiters(m, P, grad_p, wild, bcs) == chi_p);
  std::vector<double> bump = P;
  bump[5] = 10.0;  // interior cell (1, 1), a maximum of its neighbourhood
  CHECK(pressure_limiters(m, bump, grad_p, P_cfp, bcs)[5] == 0.0);
}

TEST_CASE("velocity_limiters: the previous step's V_p bounds a pressure-boundary cell",
          "[limiter]") {
  // Kidder's inner face, straightened: V linear in x on a 4x4 slab, pressure
  // boundaries at x = 0 and 1. Cell 0's extrapolation to its x = 0 nodes is
  // 1.0, below every cell's V. This stage's first-order V_p there moves with
  // the half-cell jump P_c - P*, on the wrong side of V_c (1.2 here), and
  // gives no room: chi < 1. The previous step's V_p, which followed the flow
  // (the linear field), bounds the extrapolation: chi = 1. Both are controls,
  // so the one that binds wins at each face.
  StructuredMeshSpec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.z_max = 0.25;
  const Mesh m = generate_structured_mesh(spec);
  const auto v_of = [](double x) { return Vec3{1.0 + 0.5 * x, 0.0, 0.0}; };
  std::vector<double> vx, vy, vz;
  cell_velocities(m, [&](const Vec3& x) { return v_of(x[0]); }, vx, vy, vz);
  const std::vector<Vec3> grad_p(m.num_cells(), Vec3{3.0, 0.0, 0.0});
  Mat3 A{};
  A[0][0] = 0.5;
  const std::vector<Mat3> grad_v(m.num_cells(), A);

  std::vector<Vec3> previous(m.num_nodes()), first_order(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) {
    previous[p] = v_of(m.node_x[p]);
    first_order[p] = m.node_x[p] == 0.0 ? Vec3{1.2, 0.0, 0.0} : previous[p];
  }
  BoundarySet bcs = {pressure_boundary(2.0), pressure_boundary(5.0),
                     BoundaryType::Symmetry, BoundaryType::Symmetry,
                     BoundaryType::Symmetry, BoundaryType::Symmetry};

  const auto alone = velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, bcs);
  CHECK(alone[0] < 0.5);
  const auto both =
      velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, bcs, previous);
  for (Index c = 0; c < m.num_cells(); ++c) {
    INFO("cell " << c);
    CHECK_THAT(both[c], WithinAbs(1.0, 1e-12));
  }
  // None (the first step): the first-order values alone.
  CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, bcs, {}) == alone);
  // No pressure boundary: the previous V_p is not a control either.
  const BoundarySet walls = {BoundaryType::Outflow, BoundaryType::Outflow,
                             BoundaryType::Symmetry, BoundaryType::Symmetry,
                             BoundaryType::Symmetry, BoundaryType::Symmetry};
  CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, walls, previous) ==
        velocity_limiters(m, vx, vy, vz, grad_v, grad_p));
}

TEST_CASE("velocity_limiters: projection direction and the V_c = 0 fallback",
          "[limiter]") {
  // 3x3 slab of [0,1]^2, h = 1/3. V_y = 0.1 (j - 1), so the centre cell's
  // neighbors span V_y in [-0.1, 0.1]. Its dV_y/dy = 0.9 extrapolates to
  // +-0.15 at its nodes (y offsets +-1/6): limited to 0.1/0.15 = 2/3 along y.
  const Mesh m = structured(3, 3, 1);
  std::vector<double> vx(9, 0.0), vy(9), vz(9, 0.0);
  for (Index c = 0; c < 9; ++c) vy[c] = 0.1 * static_cast<double>(c / 3 - 1);
  REQUIRE(vy[4] == 0.0);
  std::vector<Mat3> grad_v(9, Mat3{});
  grad_v[4][1][1] = 0.9;
  std::vector<Vec3> grad_p(9, Vec3{});

  SECTION("V_c = 0: along the pressure gradient") {
    grad_p[4] = {0.0, 1.0, 0.0};
    CHECK_THAT(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4],
               WithinAbs(2.0 / 3.0, 1e-14));
    grad_p[4] = {0.0, -2.0, 0.0};
    CHECK_THAT(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4],
               WithinAbs(2.0 / 3.0, 1e-14));
  }
  SECTION("V_c at round-off counts as zero: along the pressure gradient") {
    // A 1e-17 V_c (round-off next to neighbors moving at 0.1) has no
    // meaningful direction; projected on it, nothing would be limited
    // (factor 1), and a mirror cell with V_c = 0 exactly would get 2/3.
    vx[4] = 1e-17;
    grad_p[4] = {0.0, 1.0, 0.0};
    CHECK_THAT(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4],
               WithinAbs(2.0 / 3.0, 1e-14));
  }
  SECTION("V_c near rest, tangential to the gradient: along the pressure gradient") {
    // Sedov's precursor (Task 22): a cell ahead of the shock carries ~2e-7 of
    // its neighbours' speed, pointing across the incoming velocity gradient.
    // Projected on it the gradient has no component (factor 1, unlimited);
    // the cell counts as at rest and is limited along the pressure gradient.
    vx[4] = 2e-8;
    grad_p[4] = {0.0, 1.0, 0.0};
    CHECK_THAT(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4],
               WithinAbs(2.0 / 3.0, 1e-14));
  }
  SECTION("V_c = 0 and no pressure gradient: along e_x, nothing to limit") {
    CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4] == 1.0);
  }
  SECTION("V_c != 0: along V_c, not the pressure gradient") {
    for (Index c = 0; c < 9; ++c) vx[c] = 1.0;
    grad_p[4] = {0.0, 1.0, 0.0};
    CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4] == 1.0);
    // Turned towards y (V_c = 2e-3 e_y, above 1e-2 of the neighbours' 0.1),
    // the overshoot shows: the binding node is the top one, room 0.1 - 2e-3
    // against an extrapolation of 0.15.
    for (Index c = 0; c < 9; ++c) vx[c] = 0.0;
    vy[4] = 2e-3;
    grad_p[4] = {1.0, 0.0, 0.0};
    CHECK_THAT(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4],
               WithinAbs((0.1 - 2e-3) / 0.15, 1e-14));
    // Below 1e-2 of the neighbours' speed (V_c = 5e-4 e_y) it counts as at
    // rest: along the pressure gradient, e_x here, where nothing is limited.
    vy[4] = 5e-4;
    CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4] == 1.0);
  }
}

namespace {

// A velocity (and gradient, and pressure-gradient) field on the cells of a
// box mesh of [-1, 1]^3, symmetric under the reflections of x, y and z: the
// value at a centroid with positive coordinates from fixed irregular
// formulas, the others' its images. Then the whole turned by R.
struct MirrorField {
  std::vector<double> vx, vy, vz;
  std::vector<Mat3> grad_v;
  std::vector<Vec3> grad_p;
};

Vec3 turned(const Mat3& R, const Vec3& v) {
  Vec3 r{};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) r[i] += R[i][j] * v[j];
  }
  return r;
}

MirrorField mirror_field(const Mesh& m, const Mat3& R) {
  MirrorField f;
  for (const Vec3& x : cell_centers(m)) {
    const Vec3 a = {std::abs(x[0]), std::abs(x[1]), std::abs(x[2])};
    const Vec3 s = {x[0] < 0 ? -1.0 : 1.0, x[1] < 0 ? -1.0 : 1.0, x[2] < 0 ? -1.0 : 1.0};
    const auto g = [&](double k) { return std::sin(k * (a[0] + 2.1 * a[1] + 3.7 * a[2]) + k); };
    Vec3 v = {s[0] * (0.3 + g(3.0)), s[1] * (0.2 + g(5.0)), s[2] * (0.1 + g(7.0))};
    Vec3 p = {s[0] * g(2.0), s[1] * g(4.0), s[2] * g(6.0)};
    Mat3 G{};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) G[i][j] = s[i] * s[j] * 2.0 * g(1.0 + i + 3.0 * j);
    }
    // R G R^T.
    Mat3 RG{}, H{};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        for (int k = 0; k < 3; ++k) RG[i][j] += R[i][k] * G[k][j];
      }
    }
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        for (int k = 0; k < 3; ++k) H[i][j] += RG[i][k] * R[j][k];
      }
    }
    v = turned(R, v);
    f.vx.push_back(v[0]);
    f.vy.push_back(v[1]);
    f.vz.push_back(v[2]);
    f.grad_p.push_back(turned(R, p));
    f.grad_v.push_back(H);
  }
  return f;
}

// The mesh turned by R, then moved by d.
Mesh moved(Mesh m, const Mat3& R, const Vec3& d) {
  for (Index p = 0; p < m.num_nodes(); ++p) {
    const Vec3 x = turned(R, {m.node_x[p], m.node_y[p], m.node_z[p]});
    m.node_x[p] = x[0] + d[0];
    m.node_y[p] = x[1] + d[1];
    m.node_z[p] = x[2] + d[2];
  }
  return m;
}

}  // namespace

TEST_CASE("velocity_limiters: an octant between symmetry walls is limited as the full cube",
          "[limiter]") {
  // Task 49d: at a symmetry wall the controls include the mirror images of
  // C(P(c)), the cells the full domain has there. A 3x3x3 octant of the 6^3
  // cube, with irregular mirror-symmetric fields: the same chi_c(V) in every
  // cell, on the walls, their edges and the corner; on the coordinate planes
  // and with the walls anywhere (the same meshes turned and moved).
  const double c1 = std::cos(0.4), s1 = std::sin(0.4), c2 = std::cos(1.1), s2 = std::sin(1.1);
  const Mat3 identity = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  const Mat3 rotation = {{{c1, -s1 * c2, s1 * s2}, {s1, c1 * c2, -c1 * s2}, {0.0, s2, c2}}};
  const bool turn = GENERATE(false, true);
  const Mat3 R = turn ? rotation : identity;
  const Vec3 shift = turn ? Vec3{0.3, -2.0, 5.0} : Vec3{0.0, 0.0, 0.0};
  CAPTURE(turn);

  StructuredMeshSpec spec;
  spec.nx = spec.ny = spec.nz = 3;
  spec.x_min = spec.y_min = spec.z_min = 0.0;
  spec.x_max = spec.y_max = spec.z_max = 1.0;
  const Mesh octant = generate_structured_mesh(spec);
  spec.nx = spec.ny = spec.nz = 6;
  spec.x_min = spec.y_min = spec.z_min = -1.0;
  const Mesh cube = generate_structured_mesh(spec);

  const auto limiters = [&](const Mesh& m, const BoundarySet& bcs) {
    const MirrorField f = mirror_field(m, R);
    return velocity_limiters(moved(m, R, shift), f.vx, f.vy, f.vz, f.grad_v, f.grad_p,
                             std::vector<Vec3>(m.num_nodes()), bcs);
  };
  const BoundaryType S = BoundaryType::Symmetry, O = BoundaryType::Outflow,
                     W = BoundaryType::Piston;
  const auto whole = limiters(cube, {O, O, O, O, O, O});
  const auto part = limiters(octant, {S, O, S, O, S, O});
  const auto bare = limiters(octant, {O, O, O, O, O, O});
  double apart = 0.0;
  for (Index k = 0; k < 3; ++k) {
    for (Index j = 0; j < 3; ++j) {
      for (Index i = 0; i < 3; ++i) {
        INFO("cell " << i << ", " << j << ", " << k);
        const Index c = i + 3 * (j + 3 * k);
        CHECK_THAT(part[c], WithinAbs(whole[(i + 3) + 6 * ((j + 3) + 6 * (k + 3))], 1e-12));
        apart = std::max(apart, std::abs(bare[c] - part[c]));
      }
    }
  }
  CHECK(apart > 0.01);  // the images bind somewhere
  // No images at a piston (a moving wall).
  CHECK(limiters(octant, {W, O, W, O, W, O}) == bare);
}
