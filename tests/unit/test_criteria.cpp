// AMR criteria (Task 38; paper Sec. 5.3, Eqs. 27-32): the metrics Adiff and
// Ao2 (amr::indicator) and the flags with the buffer (amr::flags).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "bc.hpp"
#include "criteria.hpp"
#include "eos.hpp"
#include "hydro.hpp"
#include "limiter.hpp"
#include "mesh.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::amr::Criterion;
using hydro::amr::FlagParams;
using hydro::amr::Indicator;
using hydro::amr::flags;
using hydro::amr::indicator;
using hydro::bc::BoundarySet;
using hydro::bc::BoundaryType;
using hydro::eos::IdealGasEOS;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::NodeNeighborhoods;
using hydro::lagrangian::make_state;
using hydro::lagrangian::node_neighborhoods;
using hydro::mesh::Index;
using hydro::mesh::Mesh;
using hydro::mesh::StructuredMeshSpec;
using hydro::mesh::generate_structured_mesh;

namespace {

constexpr BoundaryType kSym = BoundaryType::Symmetry;
constexpr BoundaryType kOut = BoundaryType::Outflow;
const BoundarySet kWalls = {kSym, kSym, kSym, kSym, kSym, kSym};
const BoundarySet kOpen = {kOut, kOut, kOut, kOut, kOut, kOut};
const IdealGasEOS kGas(1.4);

double center_x(const Mesh& m, Index c) {
  double x = 0.0;
  const auto nodes = m.cell_nodes_of(c);
  for (const Index p : nodes) x += m.node_x[p] / nodes.size();
  return x;
}

// A state on m: density rho(x), at rest unless velocity is given, pressure
// 1 (internal energy P / (0.4 rho)) unless pressure is given.
template <class Rho>
HydroState state(Mesh m, Rho rho, std::vector<double> pressure = {},
                 std::vector<std::array<double, 3>> velocity = {}) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  if (pressure.empty()) pressure.assign(n, 1.0);
  if (velocity.empty()) velocity.assign(n, {0.0, 0.0, 0.0});
  std::vector<double> d(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
    d[c] = rho(center_x(m, c));
    vx[c] = velocity[c][0];
    vy[c] = velocity[c][1];
    vz[c] = velocity[c][2];
    eps[c] = pressure[c] / (0.4 * d[c]);
  }
  return make_state(std::move(m), d, vx, vy, vz, eps);
}

// A row of n cubic cells of side h along x.
Mesh row(int n, double h) {
  return generate_structured_mesh(StructuredMeshSpec{n, 1, 1, 0.0, n * h, 0.0, h, 0.0, h});
}

}  // namespace

TEST_CASE("criteria: a uniform state has metric zero, moving only if it moves", "[amr]") {
  // 4 x 3 x 2 cells, open boundaries: the nodal solve gives every node the
  // state's velocity, so the hydro's Green gradients vanish too.
  const Mesh m = generate_structured_mesh(StructuredMeshSpec{4, 3, 2, 0, 1, 0, 0.75, 0, 0.5});
  const NodeNeighborhoods nbr = node_neighborhoods(m);
  const auto n = static_cast<std::size_t>(m.num_cells());
  for (const bool moving : {false, true}) {
    INFO("moving " << moving);
    std::vector<std::array<double, 3>> v(n, {0.0, 0.0, 0.0});
    if (moving) v.assign(n, {0.4, -0.2, 0.1});
    const HydroState s = state(m, [](double) { return 1.3; }, std::vector<double>(n, 0.7), v);
    for (const Criterion criterion : {Criterion::Adiff, Criterion::Ao2}) {
      const Indicator ind = indicator(s, kOpen, kGas, criterion, nbr);
      for (Index c = 0; c < m.num_cells(); ++c) {
        INFO("cell " << c);
        CHECK_THAT(ind.metric[c], WithinAbs(0.0, 1e-13));
        CHECK(ind.moving[c] == moving);
      }
    }
  }
}

TEST_CASE("criteria: Adiff and Ao2 of a quadratic density (Eqs. 29, 31; Sec. 5.3.3)", "[amr]") {
  // rho = 1 + a x^2 on a row of cubic cells, uniform pressure, at rest, walls
  // all round. At an interior cell C(P(c)) is c - 1, c, c + 1. Adiff's
  // differences are +-2 a x h + a h^2; the least-squares gradient is the
  // central difference (the ghost images are symmetric), so Ao2's residuals
  // are a h^2 at both neighbors and 0 at c, the hydro's terms vanishing
  // (uniform pressure, at rest):
  //   A_diff = sqrt((8 a^2 x^2 h^2 + 2 a^2 h^4) / 3) / rho_c,
  //   A_o2 = sqrt(2 / 3) a h^2 / rho_c.
  // Halving h divides Ao2 by 4 and Adiff by about 2 (Sec. 5.3.3).
  const double a = 0.8;
  auto rho = [a](double x) { return 1.0 + a * x * x; };
  double o2[2], diff[2];
  for (int k = 0; k < 2; ++k) {
    const int n = 16 << k;
    const double h = 1.0 / n;
    const HydroState s = state(row(n, h), rho);
    const NodeNeighborhoods nbr = node_neighborhoods(s.mesh);
    // The cell whose center is 0.5 + h / 2 (cells are numbered along x).
    const Index c = n / 2;
    const double x = center_x(s.mesh, c);
    REQUIRE(x == 0.5 + h / 2);
    REQUIRE(nbr[c].size() == 3);
    const Indicator o = indicator(s, kWalls, kGas, Criterion::Ao2, nbr);
    const Indicator d = indicator(s, kWalls, kGas, Criterion::Adiff, nbr);
    CHECK_THAT(o.metric[c], WithinRel(std::sqrt(2.0 / 3.0) * a * h * h / rho(x), 1e-9));
    CHECK_THAT(d.metric[c],
               WithinRel(std::sqrt((8 * a * a * x * x * h * h + 2 * a * a * h * h * h * h) / 3) /
                             rho(x),
                         1e-12));
    CHECK_FALSE(o.moving[c]);
    o2[k] = o.metric[c];
    diff[k] = d.metric[c];
  }
  CHECK_THAT(o2[0] / o2[1], WithinRel(4.0 * rho(0.5 + 1.0 / 64) / rho(0.5 + 1.0 / 32), 1e-8));
  CHECK(diff[0] / diff[1] > 1.9);
  CHECK(diff[0] / diff[1] < 2.2);
}

TEST_CASE("criteria: velocity residuals along V_c, their norm near rest", "[amr]") {
  // A row of 5 cubic cells, uniform density and pressure; Adiff, so that
  // only the differences of Eq. 29 enter.
  const double h = 0.2;
  const Mesh m = row(5, h);
  const NodeNeighborhoods nbr = node_neighborhoods(m);
  auto one = [](double) { return 1.0; };
  const double sound = std::sqrt(1.4);  // rho = P = 1

  // Moving along x, cell 3 with a transverse component: the differences
  // projected on cell 2's direction (x) vanish.
  std::vector<std::array<double, 3>> v(5, {1.0, 0.0, 0.0});
  v[3] = {1.0, 0.5, 0.0};
  Indicator ind = indicator(state(m, one, {}, v), kWalls, kGas, Criterion::Adiff, nbr);
  CHECK(ind.metric[1] == 0.0);
  CHECK(ind.metric[2] == 0.0);
  // Cell 3's own direction is (2, 1) / sqrt(5): its neighbors differ by
  // (0, -0.5, 0), -0.5 / sqrt(5) along it; D = max(a, |V_3|) = a.
  CHECK_THAT(ind.metric[3], WithinRel(std::sqrt(2 * 0.25 / 5 / 3) / sound, 1e-14));
  CHECK(ind.moving[0]);

  // At rest but for cell 3: cell 2 is near rest (V_2 = 0), so the norm of
  // V_3 - V_2 enters, over D = a.
  v.assign(5, {0.0, 0.0, 0.0});
  v[3] = {0.3, 0.4, 0.0};
  ind = indicator(state(m, one, {}, v), kWalls, kGas, Criterion::Adiff, nbr);
  CHECK_THAT(ind.metric[2], WithinRel(std::sqrt(0.25 / 3) / sound, 1e-14));
  CHECK(ind.metric[0] == 0.0);
  CHECK_FALSE(ind.moving[0]);
  CHECK(ind.moving[2]);
  CHECK(ind.moving[4]);
}

TEST_CASE("criteria: a cold gas at rest next to a pressure jump", "[amr]") {
  // P = 0 (a = 0) but in cell 3: the relative pressure difference of cells 2
  // and 4 has no scale, so it is infinite; cell 0's is zero.
  const Mesh m = row(6, 0.1);
  const NodeNeighborhoods nbr = node_neighborhoods(m);
  std::vector<double> p(6, 0.0);
  p[3] = 1.0;
  const HydroState s = state(m, [](double) { return 1.0; }, p);
  const Indicator ind = indicator(s, kWalls, kGas, Criterion::Adiff, nbr);
  CHECK(ind.metric[0] == 0.0);
  CHECK(ind.metric[2] == std::numeric_limits<double>::infinity());
  CHECK(ind.metric[4] == std::numeric_limits<double>::infinity());
  CHECK(std::isfinite(ind.metric[3]));
}

TEST_CASE("criteria: flags with the threshold, the buffer and the levels", "[amr]") {
  // A row of 9 cells, C(P(c)) = c - 1, c, c + 1; T = 1, eps_T = 0.2.
  const Mesh m = row(9, 1.0);
  const NodeNeighborhoods nbr = node_neighborhoods(m);
  Indicator ind;
  ind.metric = {0.1, 0.1, 0.5, 2.0, 0.5, 0.1, 0.19, 0.2, 3.0};
  ind.moving.assign(9, true);
  ind.moving[8] = false;  // Eq. 27: at rest, not refined
  const std::vector<int> level = {1, 1, 1, 0, 2, 1, 1, 1, 1};
  FlagParams p{1.0, 0.2, 2, 1};
  // Cell 3 asks; 2 and 4 are its buffer (4 is at max_level: kept); 0, 1, 5
  // and 6 are below 0.2 (coarsened); 7 is not below it; 8 is not moving
  // (kept: above 0.2).
  CHECK(flags(ind, level, nbr, p) == std::vector<int>{-1, -1, 1, 1, 0, -1, -1, 0, 0});
  p.buffer = 0;
  CHECK(flags(ind, level, nbr, p) == std::vector<int>{-1, -1, 0, 1, 0, -1, -1, 0, 0});
  p.buffer = 2;
  CHECK(flags(ind, level, nbr, p) == std::vector<int>{-1, 1, 1, 1, 0, 1, -1, 0, 0});
  // Level 0 cells are never coarsened.
  CHECK(flags(ind, std::vector<int>(9, 0), nbr, {1.0, 0.2, 2, 1}) ==
        std::vector<int>{0, 0, 1, 1, 1, 0, 0, 0, 0});
  CHECK_THROWS_AS(flags(ind, std::vector<int>(8, 0), nbr, p), std::invalid_argument);
  CHECK_THROWS_AS(flags(ind, level, nbr, {0.0, 0.2, 2, 1}), std::invalid_argument);
}
