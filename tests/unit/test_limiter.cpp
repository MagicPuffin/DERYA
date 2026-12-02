#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <vector>

#include "gradients.hpp"
#include "hydro.hpp"
#include "limiter.hpp"
#include "mesh.hpp"

using Catch::Matchers::WithinAbs;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::bc::Mat3;
using hydro::bc::pressure_boundary;
using hydro::lagrangian::CellGradients;
using hydro::lagrangian::CornerValues;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::barth_jespersen;
using hydro::lagrangian::cell_centers;
using hydro::lagrangian::cell_face_vectors;
using hydro::lagrangian::minmod;
using hydro::lagrangian::mm_gradients;
using hydro::lagrangian::node_gradients;
using hydro::lagrangian::node_neighborhoods;
using hydro::lagrangian::pressure_limiters;
using hydro::lagrangian::velocity_limiters;
using hydro::mesh::Index;
using hydro::mesh::kFacesPerCell;
using hydro::mesh::kHexFaceNodes;
using hydro::mesh::kNodesPerFace;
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
  REQUIRE(nbr.size() == 9);
  CHECK(nbr[4] == std::vector<Index>{0, 1, 2, 3, 4, 5, 6, 7, 8});
  CHECK(nbr[0] == std::vector<Index>{0, 1, 3, 4});
  CHECK(nbr[1] == std::vector<Index>{0, 1, 2, 3, 4, 5});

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

  std::vector<CornerValues> P_cfp(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        P_cfp[c][l][n] = p_of(m.node_x[m.cell_nodes[c][kHexFaceNodes[l][n]]]);
      }
    }
  }
  std::vector<Vec3> V_p(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) V_p[p] = v_of(m.node_x[p]);

  BoundarySet bcs = {BoundaryType::Symmetry, BoundaryType::Symmetry,
                     BoundaryType::Symmetry, BoundaryType::Symmetry,
                     BoundaryType::Symmetry, BoundaryType::Symmetry};

  // Without them, or on walls only: first order at both x boundaries.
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
  std::vector<CornerValues> wild = P_cfp;
  for (int n = 0; n < kNodesPerFace; ++n) wild[5][1][n] = 100.0;  // +x, interior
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
  // Walls only: the previous V_p is not a control either.
  const BoundarySet walls = {BoundaryType::Symmetry, BoundaryType::Symmetry,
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

// Linear P = p0 + a . x and V = b + A x, sampled as the scheme samples them:
// cell values at the node averages, nodal values (P_cfp on every face, V_p)
// at the nodes, the boundary values the MM limiter's dual cells take.
struct LinearFields {
  std::vector<double> P, vx, vy, vz;
  std::vector<CornerValues> P_cfp;
  std::vector<Vec3> V_p;
};

LinearFields sample_linear(const Mesh& m, double p0, const Vec3& a, const Vec3& b,
                           const Mat3& A) {
  const auto p_of = [&](const Vec3& x) { return p0 + a[0] * x[0] + a[1] * x[1] + a[2] * x[2]; };
  const auto v_of = [&](const Vec3& x) {
    Vec3 v;
    for (int i = 0; i < 3; ++i) v[i] = b[i] + A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return v;
  };
  const auto node = [&](Index p) { return Vec3{m.node_x[p], m.node_y[p], m.node_z[p]}; };
  LinearFields f;
  const auto xc = cell_centers(m);
  f.P.resize(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) f.P[c] = p_of(xc[c]);
  cell_velocities(m, v_of, f.vx, f.vy, f.vz);
  f.P_cfp.resize(m.num_cells());
  for (Index c = 0; c < m.num_cells(); ++c) {
    for (int l = 0; l < kFacesPerCell; ++l) {
      for (int n = 0; n < kNodesPerFace; ++n) {
        f.P_cfp[c][l][n] = p_of(node(m.cell_nodes[c][kHexFaceNodes[l][n]]));
      }
    }
  }
  f.V_p.resize(m.num_nodes());
  for (Index p = 0; p < m.num_nodes(); ++p) f.V_p[p] = v_of(node(p));
  return f;
}

// Box slab of [0.3, 1.3] x [0.2, 0.8] x [z_min, z_min + 0.1], non-cubic
// cells, away from the origin (so e_r is not along an axis).
Mesh box_slab(double z_min = 0.0) {
  StructuredMeshSpec spec;
  spec.nx = 5;
  spec.ny = 3;
  spec.x_min = 0.3;
  spec.x_max = 1.3;
  spec.y_min = 0.2;
  spec.y_max = 0.8;
  spec.z_min = z_min;
  spec.z_max = z_min + 0.1;
  return generate_structured_mesh(spec);
}

// Whether node p is on both an x and a y side of the box slab.
bool is_rectangle_corner(const Mesh& m, Index p) {
  const bool x_side = m.node_x[p] < 0.3 + 1e-12 || m.node_x[p] > 1.3 - 1e-12;
  const bool y_side = m.node_y[p] < 0.2 + 1e-12 || m.node_y[p] > 0.8 - 1e-12;
  return x_side && y_side;
}

// Whether cell c has a node at a corner of the box slab's (x, y) rectangle.
bool is_corner_cell(const Mesh& m, Index c) {
  for (const Index p : m.cell_nodes[c]) {
    if (is_rectangle_corner(m, p)) return true;
  }
  return false;
}

}  // namespace

TEST_CASE("minmod: thesis Eq. 2.39 by hand", "[limiter]") {
  CHECK(minmod({2.0, 0.5, 3.0}) == 0.5);
  CHECK(minmod({-2.0, -0.5, -3.0}) == -0.5);
  CHECK(minmod({2.0, -0.5, 3.0}) == 0.0);  // signs differ
  CHECK(minmod({2.0, 0.0, 3.0}) == 0.0);
  CHECK(minmod({1.5}) == 1.5);
  CHECK(minmod({}) == 0.0);
}

TEST_CASE("node_gradients: exact for linear fields, boundary nodes included",
          "[limiter]") {
  // Thesis Eqs. 2.32-2.33 on the dual cell of each node, its boundary part
  // carrying the nodal values. On a box mesh every corner volume is V_c / 8
  // and the dual-cell Green formula is exact for a linear field at an
  // interior node. On the boundary the nodal values sit at x_p, not at the
  // centre of the dual cell's boundary piece, so the term d_i g_i of the
  // cells' offsets d = x_c - x_p leaks into the other components wherever
  // the cells at p do not balance d_i, i.e. across two boundaries. A slab
  // one cell thick has every node on a z wall: an in-plane field is still
  // exact in-plane, except at the four corners of the (x, y) rectangle,
  // where one cell gives (grad phi)_p = -(g . d) n_cp / v_p, exact only
  // along the axes (the radial flows the limiter is for meet their corners
  // along one).
  const Vec3 b = {0.2, -0.6, 1.5};
  {
    const Mesh m3 = structured(3, 3, 3);
    const Vec3 a = {0.7, -1.3, 0.4};
    const Mat3 A = {{{1.0, -0.5, 0.25}, {2.0, 0.3, -1.1}, {-0.4, 0.9, 1.7}}};
    const LinearFields f = sample_linear(m3, 4.0, a, b, A);
    const auto g =
        node_gradients(m3, cell_face_vectors(m3), f.P, f.vx, f.vy, f.vz, f.P_cfp, f.V_p);
    REQUIRE(g.pressure.size() == static_cast<std::size_t>(m3.num_nodes()));
    for (const Index p : {21, 22, 25, 26, 37, 38, 41, 42}) {  // the 2x2x2 interior nodes
      INFO("node " << p);
      for (int j = 0; j < 3; ++j) {
        CHECK_THAT(g.pressure[p][j], WithinAbs(a[j], 1e-12));
        for (int i = 0; i < 3; ++i) CHECK_THAT(g.velocity[p][i][j], WithinAbs(A[i][j], 1e-12));
      }
    }
  }

  const Mesh m = box_slab();
  const auto faces = cell_face_vectors(m);
  const Vec3 a = {0.7, -1.3, 0.0};
  const Mat3 A = {{{1.0, -0.5, 0.0}, {2.0, 0.3, 0.0}, {0.0, 0.0, 0.0}}};
  const LinearFields f = sample_linear(m, 4.0, a, b, A);
  const auto g = node_gradients(m, faces, f.P, f.vx, f.vy, f.vz, f.P_cfp, f.V_p);
  int checked = 0;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (is_rectangle_corner(m, p)) continue;
    INFO("node " << p);
    ++checked;
    for (int j = 0; j < 2; ++j) {
      CHECK_THAT(g.pressure[p][j], WithinAbs(a[j], 1e-12));
      for (int i = 0; i < 2; ++i) CHECK_THAT(g.velocity[p][i][j], WithinAbs(A[i][j], 1e-12));
    }
  }
  CHECK(checked == 24 * 2 - 8);

  // At the corners, a gradient along x is exact in x.
  const LinearFields fx = sample_linear(m, 4.0, Vec3{0.7, 0.0, 0.0}, b, Mat3{});
  const auto gx = node_gradients(m, faces, fx.P, fx.vx, fx.vy, fx.vz, fx.P_cfp, fx.V_p);
  for (Index p = 0; p < m.num_nodes(); ++p) {
    INFO("node " << p);
    CHECK_THAT(gx.pressure[p][0], WithinAbs(0.7, 1e-12));
  }

  // A constant field has zero gradient on a distorted mesh (closure).
  Mesh d = structured(3, 3, 2);
  for (Index p = 0; p < d.num_nodes(); ++p) {
    d.node_x[p] += 0.05 * std::sin(7.0 * d.node_y[p] + 3.0 * d.node_z[p]);
    d.node_y[p] += 0.04 * std::cos(5.0 * d.node_x[p]);
  }
  const LinearFields k = sample_linear(d, 2.5, Vec3{}, Vec3{0.3, -0.2, 0.1}, Mat3{});
  const auto gk = node_gradients(d, cell_face_vectors(d), k.P, k.vx, k.vy, k.vz, k.P_cfp, k.V_p);
  for (Index p = 0; p < d.num_nodes(); ++p) {
    INFO("node " << p);
    for (int j = 0; j < 3; ++j) {
      CHECK_THAT(gk.pressure[p][j], WithinAbs(0.0, 1e-12));
      for (int i = 0; i < 3; ++i) CHECK_THAT(gk.velocity[p][i][j], WithinAbs(0.0, 1e-12));
    }
  }
}

TEST_CASE("mm_gradients: projections on the pressure-gradient direction",
          "[limiter]") {
  // Thesis Eqs. 2.36-2.38: grad P_c = minmod_p(grad P_p . xi) xi and
  // grad V_c = minmod_p(xi . grad V_p xi) xi (x) xi, xi = (grad P)_c / |.|.
  const Mesh m = box_slab();
  const auto faces = cell_face_vectors(m);
  const auto xc = cell_centers(m);

  SECTION("linear fields: P exact, V reduced to its xi xi part") {
    const Vec3 a = {0.6, 0.8, 0.0};  // |a| = 1, so xi = a
    const Mat3 A = {{{1.0, -0.5, 0.0}, {2.0, 0.3, 0.0}, {0.0, 0.0, 0.0}}};
    const LinearFields f = sample_linear(m, 4.0, a, Vec3{0.1, 0.2, 0.0}, A);
    CellGradients cell;
    cell.pressure.assign(m.num_cells(), a);
    cell.velocity.assign(m.num_cells(), A);
    const auto g = mm_gradients(m, faces, f.P, f.vx, f.vy, f.vz, cell, f.P_cfp, f.V_p);
    double s = 0.0;  // xi . A xi
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) s += a[i] * A[i][j] * a[j];
    }
    for (Index c = 0; c < m.num_cells(); ++c) {
      if (is_corner_cell(m, c)) continue;  // node_gradients' corner columns
      INFO("cell " << c);
      for (int j = 0; j < 3; ++j) {
        CHECK_THAT(g.pressure[c][j], WithinAbs(a[j], 1e-12));
        for (int i = 0; i < 3; ++i) {
          CHECK_THAT(g.velocity[c][i][j], WithinAbs(s * a[i] * a[j], 1e-12));
        }
      }
    }
  }
  SECTION("a 1D flow along the pressure gradient is not limited") {
    // The 1D minmod limit of the thesis: V = (0.5 x, 0, 0), P = 2 - 3 x.
    // Along an axis, the corner cells too.
    Mat3 A{};
    A[0][0] = 0.5;
    const LinearFields f = sample_linear(m, 2.0, Vec3{-3.0, 0.0, 0.0}, Vec3{}, A);
    CellGradients cell;
    cell.pressure.assign(m.num_cells(), Vec3{-3.0, 0.0, 0.0});
    cell.velocity.assign(m.num_cells(), A);
    const auto g = mm_gradients(m, faces, f.P, f.vx, f.vy, f.vz, cell, f.P_cfp, f.V_p);
    for (Index c = 0; c < m.num_cells(); ++c) {
      INFO("cell " << c);
      CHECK_THAT(g.pressure[c][0], WithinAbs(-3.0, 1e-12));
      CHECK_THAT(g.velocity[c][0][0], WithinAbs(0.5, 1e-12));
      CHECK_THAT(g.velocity[c][1][1], WithinAbs(0.0, 1e-12));
    }
  }
  SECTION("no pressure gradient: along e_r = x_c / |x_c|") {
    // Uniform expansion V = 0.5 (x, y, 0) at constant P: grad V_p = 0.5
    // diag(1, 1, 0) at every node, so grad V_c = 0.5 e_r (x) e_r. The slab
    // straddles z = 0, so e_r is in-plane.
    const Mesh m = box_slab(-0.05);
    const auto faces = cell_face_vectors(m);
    const auto xc = cell_centers(m);
    Mat3 A{};
    A[0][0] = A[1][1] = 0.5;
    const LinearFields f = sample_linear(m, 1.0, Vec3{}, Vec3{}, A);
    CellGradients cell;
    cell.pressure.assign(m.num_cells(), Vec3{});
    cell.velocity.assign(m.num_cells(), A);
    const auto g = mm_gradients(m, faces, f.P, f.vx, f.vy, f.vz, cell, f.P_cfp, f.V_p);
    for (Index c = 0; c < m.num_cells(); ++c) {
      if (is_corner_cell(m, c)) continue;
      INFO("cell " << c);
      const double r = std::sqrt(xc[c][0] * xc[c][0] + xc[c][1] * xc[c][1] +
                                 xc[c][2] * xc[c][2]);
      for (int i = 0; i < 3; ++i) {
        CHECK_THAT(g.pressure[c][i], WithinAbs(0.0, 1e-12));
        for (int j = 0; j < 3; ++j) {
          CHECK_THAT(g.velocity[c][i][j], WithinAbs(0.5 * xc[c][i] * xc[c][j] / (r * r), 1e-12));
        }
      }
    }
  }
  SECTION("an extremum: nodal gradients of both signs give zero") {
    // P = (x - 0.8)^2, smallest in column 2 (x_c = 0.8, nodes at 0.7 and
    // 0.9, h = 0.2): its nodal gradients have opposite signs, so zero. Column
    // 1 (nodes at 0.5 and 0.7, gradients -0.6 and -0.2) gets the smaller,
    // -0.2, against its cell gradient's -0.4.
    LinearFields f = sample_linear(m, 0.0, Vec3{}, Vec3{}, Mat3{});
    CellGradients cell;
    cell.pressure.resize(m.num_cells());
    cell.velocity.assign(m.num_cells(), Mat3{});
    for (Index c = 0; c < m.num_cells(); ++c) {
      f.P[c] = (xc[c][0] - 0.8) * (xc[c][0] - 0.8);
      cell.pressure[c] = {2.0 * (xc[c][0] - 0.8), 0.0, 0.0};
    }
    for (Index c = 0; c < m.num_cells(); ++c) {
      for (int l = 0; l < kFacesPerCell; ++l) {
        for (int n = 0; n < kNodesPerFace; ++n) {
          const double x = m.node_x[m.cell_nodes[c][kHexFaceNodes[l][n]]];
          f.P_cfp[c][l][n] = (x - 0.8) * (x - 0.8);
        }
      }
    }
    const auto g = mm_gradients(m, faces, f.P, f.vx, f.vy, f.vz, cell, f.P_cfp, f.V_p);
    for (Index j = 0; j < 3; ++j) {
      INFO("row " << j);
      CHECK(g.pressure[j * 5 + 2] == Vec3{});
      CHECK_THAT(g.pressure[j * 5 + 1][0], WithinAbs(-0.2, 1e-12));
      CHECK(g.pressure[j * 5 + 1][1] == 0.0);
    }
  }
}
