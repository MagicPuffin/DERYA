#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

#include "eos.hpp"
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
using hydro::lagrangian::CornerState;
using hydro::lagrangian::FaceCornerValues;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::SplitVelocityLimiters;
using hydro::lagrangian::Vec3;
using hydro::lagrangian::barth_jespersen;
using hydro::lagrangian::cell_centers;
using hydro::lagrangian::node_neighborhoods;
using hydro::lagrangian::pressure_limiters;
using hydro::lagrangian::reconstructed_corners;
using hydro::lagrangian::split_velocity_limiters;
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

// The second-order corner states of the given velocities and gradients
// (reconstructed_corners at unit density and internal energy, the pressure
// gradient zero), with SP-V's factors or the split's.
template <class VelocityFactors>
CornerState corners(const Mesh& m, const std::vector<double>& vx, const std::vector<double>& vy,
                    const std::vector<double>& vz, const std::vector<Mat3>& grad_v,
                    const VelocityFactors& chi_v) {
  const std::vector<double> ones(m.num_cells(), 1.0);
  const HydroState s = hydro::lagrangian::make_state(m, ones, vx, vy, vz, ones);
  const auto thermo = hydro::lagrangian::cell_thermo(s, hydro::lagrangian::cell_face_vectors(m),
                                                     hydro::eos::IdealGasEOS(1.4));
  const CellGradients g{std::vector<Vec3>(m.num_cells(), Vec3{}), grad_v};
  return reconstructed_corners(s, thermo, g, ones, chi_v);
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

TEST_CASE("split_velocity_limiters: the part across V_c by its own controls", "[limiter]") {
  // The 3x3 slab above (h = 1/3), every cell moving at V_x = 1 and V_y =
  // 0.1 (j - 1): the centre cell's neighbours' velocities across u = e_x span
  // |V_y| <= 0.1. Its dV_y/dy = 0.9 extrapolates to +-0.15 across u at its
  // nodes. SP-V leaves it (nothing along u to limit: chi = 1); the split
  // cuts it to 0.1 / 0.15 = 2/3 and leaves the part along u to SP-V's factor.
  const Mesh m = structured(3, 3, 1);
  std::vector<double> vx(9, 1.0), vy(9), vz(9, 0.0);
  for (Index c = 0; c < 9; ++c) vy[c] = 0.1 * static_cast<double>(c / 3 - 1);
  std::vector<Mat3> grad_v(9, Mat3{});
  grad_v[4][1][1] = 0.9;
  const std::vector<Vec3> grad_p(9, Vec3{});

  CHECK(velocity_limiters(m, vx, vy, vz, grad_v, grad_p)[4] == 1.0);
  const SplitVelocityLimiters split = split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  CHECK(split.along == velocity_limiters(m, vx, vy, vz, grad_v, grad_p));
  CHECK_THAT(split.across[4], WithinAbs(2.0 / 3.0, 1e-14));
  CHECK(split.direction[4] == Vec3{1.0, 0.0, 0.0});
  // Within the controls' room nothing is cut: dV_y/dy = 0.6 reaches 0.1.
  grad_v[4][1][1] = 0.5;
  CHECK(split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p).across[4] == 1.0);
  // A gradient along u alone has no part across it.
  grad_v[4] = Mat3{};
  grad_v[4][0][0] = 50.0;
  CHECK(split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p).across[4] == 1.0);
}

TEST_CASE("split_velocity_limiters: a speed maximum's layers apart by round-off", "[limiter]") {
  // Task 40c's mechanism, small: a 3x3x2 slab of cubes (h = 1/3) whose centre
  // column (cells 4 and 13) is the fastest of its stencil, V = e_x, and its
  // neighbours turn away at 0.9 (cos t, sin t, 0), t = 0.3 (j - 1). Every
  // cell's gradient has a small part along u = e_x (dV_x/dx = 3e-3, a
  // projected jump of +-5e-4 at the nodes) and a large one across it
  // (dV_y/dy = 0.8, +-0.133), as next to Sedov's axis. The upper layer is
  // faster by a round-off d = 1e-12. Barth-Jespersen along u then gives the
  // lower cell d / 5e-4 = 2e-9 and the upper one 0 (its own value is the
  // largest). SP-V scales the whole gradient by these, so the column's
  // corner velocities part by 2e-9 x 0.133, 267 d: its round-off handed back
  // multiplied by the part across u over the projected jump. With the split
  // the part across u has its own factor (1 in both cells: the neighbours
  // reach 0.9 sin 0.3 = 0.27 across u), and the corners part by 2 d.
  StructuredMeshSpec spec;
  spec.nx = 3;
  spec.ny = 3;
  spec.nz = 2;
  spec.z_max = 2.0 / 3.0;
  const Mesh m = generate_structured_mesh(spec);
  const double d = 1e-12;
  std::vector<double> vx(18), vy(18), vz(18, 0.0);
  for (Index c = 0; c < 18; ++c) {
    const double t = 0.3 * static_cast<double>(c % 9 / 3 - 1);
    vx[c] = 0.9 * std::cos(t);
    vy[c] = 0.9 * std::sin(t);
  }
  vx[4] = 1.0;
  vy[4] = 0.0;
  vx[13] = 1.0 + d;
  vy[13] = 0.0;
  Mat3 G{};
  G[0][0] = 3e-3;
  G[1][1] = 0.8;
  const std::vector<Mat3> grad_v(18, G);
  const std::vector<Vec3> grad_p(18, Vec3{});

  // The largest difference between the two cells' velocities at the
  // matching corners (the same offset from their centres in x and y).
  const auto parted = [&](const CornerState& r) {
    const auto lower = m.corners(4), upper = m.corners(13);
    REQUIRE(lower.size() == upper.size());
    double worst = 0.0;
    for (Index k = 0; k < lower.size(); ++k) {
      const Index g = lower.first + k, h = upper.first + k;
      REQUIRE(m.node_x[m.cell_nodes[g]] == m.node_x[m.cell_nodes[h]]);
      REQUIRE(m.node_y[m.cell_nodes[g]] == m.node_y[m.cell_nodes[h]]);
      for (int i = 0; i < 3; ++i) {
        worst = std::max(worst, std::abs(r.velocity[g][i] - r.velocity[h][i]));
      }
    }
    return worst;
  };

  const auto chi = velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  CHECK_THAT(chi[4], WithinAbs(d / 5e-4, 1e-12));
  CHECK(chi[13] == 0.0);
  const double spv = parted(corners(m, vx, vy, vz, grad_v, chi));
  CHECK(spv > 100.0 * d);

  const SplitVelocityLimiters split = split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  CHECK(split.along == chi);
  CHECK(split.across[4] == 1.0);
  CHECK(split.across[13] == 1.0);
  const double ours = parted(corners(m, vx, vy, vz, grad_v, split));
  INFO("corners parted by " << spv / d << " d with SP-V, " << ours / d << " d split");
  CHECK(ours <= 3.0 * d);
}

TEST_CASE("split_velocity_limiters: a 1D field keeps SP-V's corners", "[limiter]") {
  // The 1D slab of the column test above: V_x = 0.5 + cos 4x, its gradient
  // over-steep. Along u = +-e_x the factor is SP-V's, and across u there is
  // nothing, so the corners are SP-V's exactly. With round-off across the
  // flow (V_y and dV_y/dx at 1e-16 and 1e-15) they stay SP-V's to round-off.
  StructuredMeshSpec spec;
  spec.nx = 10;
  spec.ny = 4;
  spec.y_max = 0.4;
  spec.z_max = 0.1;
  const Mesh m = generate_structured_mesh(spec);
  const auto xc = cell_centers(m);
  std::vector<Vec3> grad_p(m.num_cells());
  std::vector<Mat3> grad_v(m.num_cells(), Mat3{});
  for (Index c = 0; c < m.num_cells(); ++c) {
    const double x = xc[c][0];
    grad_p[c] = {1.3 * 5.0 * std::cos(5.0 * x), 0.0, 0.0};
    grad_v[c][0][0] = -1.3 * 4.0 * std::sin(4.0 * x);
  }
  std::vector<double> vx, vy, vz;
  cell_velocities(m, [](const Vec3& x) {
    return Vec3{0.5 + std::cos(4.0 * x[0]), 0.0, 0.0};
  }, vx, vy, vz);

  const auto chi = velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  const SplitVelocityLimiters split = split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  CHECK(split.along == chi);
  const CornerState spv = corners(m, vx, vy, vz, grad_v, chi);
  CHECK(corners(m, vx, vy, vz, grad_v, split).velocity == spv.velocity);

  for (Index c = 0; c < m.num_cells(); ++c) {
    vy[c] = 1e-16 * std::sin(7.0 * static_cast<double>(c));
    grad_v[c][1][0] = 1e-15 * std::cos(3.0 * static_cast<double>(c));
  }
  const auto noisy =
      corners(m, vx, vy, vz, grad_v, velocity_limiters(m, vx, vy, vz, grad_v, grad_p));
  const auto ours =
      corners(m, vx, vy, vz, grad_v, split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p));
  double worst = 0.0;
  for (Index g = 0; g < m.num_corners(); ++g) {
    for (int i = 0; i < 3; ++i) {
      worst = std::max(worst, std::abs(ours.velocity[g][i] - noisy.velocity[g][i]));
    }
  }
  CHECK(worst < 1e-14);
}

TEST_CASE("split_velocity_limiters: pressure-boundary node velocities bound the part across",
          "[limiter]") {
  // A 4x4 slab of [0,1]^2 (h = 1/4) moving at V = e_x everywhere, so no cell
  // has room across u = e_x, and every cell's gradient has dV_y/dx = 0.4
  // (+-0.05 across u at its nodes): the split cuts it to 0 everywhere. With
  // pressure boundaries at x = 0 and 1 the node velocities of a cell's
  // pressure faces are controls too, as along u (velocity_limiters): V_p =
  // (1, 0.025, 0) gives the boundary cells 0.025 / 0.05 = 1/2; the previous
  // step's (1, 0.04, 0) next to it, 0.8 (the looser control binds). On walls
  // they are not used.
  StructuredMeshSpec spec;
  spec.nx = 4;
  spec.ny = 4;
  spec.z_max = 0.25;
  const Mesh m = generate_structured_mesh(spec);
  const std::vector<double> vx(16, 1.0), vy(16, 0.0), vz(16, 0.0);
  Mat3 G{};
  G[1][0] = 0.4;
  const std::vector<Mat3> grad_v(16, G);
  const std::vector<Vec3> grad_p(16, Vec3{});
  const std::vector<Vec3> first_order(m.num_nodes(), Vec3{1.0, 0.025, 0.0});
  const std::vector<Vec3> previous(m.num_nodes(), Vec3{1.0, 0.04, 0.0});
  const auto nbr = node_neighborhoods(m);
  const BoundarySet walls = {BoundaryType::Symmetry, BoundaryType::Symmetry,
                             BoundaryType::Symmetry, BoundaryType::Symmetry,
                             BoundaryType::Symmetry, BoundaryType::Symmetry};
  BoundarySet bcs = walls;
  bcs[0] = pressure_boundary(2.0);
  bcs[1] = pressure_boundary(5.0);

  const auto none = split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p);
  CHECK(none.across == std::vector<double>(16, 0.0));
  CHECK(split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, walls, previous, nbr)
            .across == none.across);
  const auto alone =
      split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, bcs, {}, nbr);
  const auto both =
      split_velocity_limiters(m, vx, vy, vz, grad_v, grad_p, first_order, bcs, previous, nbr);
  for (Index c = 0; c < 16; ++c) {
    INFO("cell " << c);
    const bool boundary = c % 4 == 0 || c % 4 == 3;
    CHECK_THAT(alone.across[c], WithinAbs(boundary ? 0.5 : 0.0, 1e-14));
    CHECK_THAT(both.across[c], WithinAbs(boundary ? 0.8 : 0.0, 1e-14));
  }
}
