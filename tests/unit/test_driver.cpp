#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "deck.hpp"
#include "driver.hpp"
#include "eos.hpp"
#include "gradients.hpp"
#include "hydro.hpp"
#include "layouts.hpp"
#include "mesh.hpp"
#include "scheme.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hydro::bc::BoundaryType;
using hydro::io::Deck;
using hydro::io::parse_deck;
using hydro::io::thin_slab_warnings;
using hydro::lagrangian::HydroState;
using hydro::lagrangian::Vec3;
using hydro::mesh::Index;
using hydro::mesh::StructuredMeshSpec;
using nlohmann::json;

namespace {

// A small valid deck: 4x1x1 cells of [0,1]x[0,0.25]x[0,0.25], a two-state
// tube with walls everywhere.
json small_deck() {
  return json::parse(R"({
    "mesh": {"cells": [4, 1, 1], "min": [0, 0, 0], "max": [1, 0.25, 0.25]},
    "eos": {"type": "ideal_gas", "gamma": 1.4},
    "boundaries": {"x_min": "symmetry", "x_max": "outflow", "y_min": "symmetry",
                   "y_max": "symmetry", "z_min": "symmetry", "z_max": "symmetry"},
    "initial": {
      "background": {"density": 0.125, "pressure": 0.1},
      "regions": [{"min": [0, 0, 0], "max": [0.5, 1, 1], "density": 1,
                   "velocity": [0.5, 0, 0], "pressure": 1}]
    },
    "time": {"t_end": 0.2}
  })");
}

void check_rejected(const json& j, const std::string& message) {
  CHECK_THROWS_WITH(parse_deck(j.dump()), ContainsSubstring(message));
}

// Runs the hydro_run executable on the deck file and returns its dump,
// written to a temporary file named after `name`.
json run_hydro_deck(const std::string& deck_path, const std::string& name) {
  const auto dump_path =
      (std::filesystem::temp_directory_path() / ("hydro_test_" + name + "_dump.json")).string();
  std::filesystem::remove(dump_path);
  const std::string cmd = std::string("\"") + HYDRO_RUN_EXE + "\" \"" + deck_path +
                          "\" \"" + dump_path + "\" > /dev/null";
  REQUIRE(std::system(cmd.c_str()) == 0);
  std::ifstream in(dump_path);
  REQUIRE(in);
  const json dump = json::parse(in);
  std::filesystem::remove(dump_path);
  CHECK(dump["format"] == "hydro-dump-0");
  return dump;
}

// Runs the hydro_run executable on decks/<name>.json and returns its dump.
json run_hydro(const std::string& name) {
  return run_hydro_deck(std::string(DECK_DIR) + "/" + name + ".json", name);
}

json read_deck_json(const std::string& name) {
  std::ifstream in(std::string(DECK_DIR) + "/" + name + ".json");
  REQUIRE(in);
  return json::parse(in);
}

json read_oracle(const std::string& name) {
  std::ifstream in(std::string(ORACLE_DATA_DIR) + "/" + name + ".json");
  REQUIRE(in);
  return json::parse(in);
}

// Linear interpolation of an oracle field, except across the oracle's
// "jumps" (when it lists them): a point on either side of a jump between two
// samples takes the sample on its own side, since interpolating would invent
// values the exact solution never takes.
double exact_at(const json& oracle, const std::vector<double>& field, double x) {
  const auto xs = oracle["x"].get<std::vector<double>>();
  std::size_t i = 1;
  while (i + 1 < xs.size() && xs[i] < x) ++i;
  if (oracle.contains("jumps")) {
    for (const double jump : oracle["jumps"].get<std::vector<double>>()) {
      if (xs[i - 1] < jump && jump <= xs[i]) return x < jump ? field[i - 1] : field[i];
    }
  }
  const double w = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
  return (1.0 - w) * field[i - 1] + w * field[i];
}

// L1 density error of a slab dump: sum_c |rho_c - rho(x_c)| V_c / area, with
// area the fixed y-z cross-section, so V_c / area is the cell's length.
double l1_density_error(const json& dump, const json& oracle, double area) {
  const auto& cells = dump["cells"];
  const auto x = cells["centroid_x"].get<std::vector<double>>();
  const auto volume = cells["volume"].get<std::vector<double>>();
  const auto rho = cells["density"].get<std::vector<double>>();
  const auto rho_ex = oracle["density"].get<std::vector<double>>();
  double l1 = 0.0;
  for (std::size_t c = 0; c < x.size(); ++c) {
    l1 += std::abs(rho[c] - exact_at(oracle, rho_ex, x[c])) * volume[c] / area;
  }
  return l1;
}

// For each cell of a, the cell of b whose centroid (node average) is the
// same to 1e-12 of the mesh's extent: two producers' meshes of one box
// matched cell by cell (decisions.md, "Ordering"). Exactly one must match.
std::vector<Index> match_cells(const hydro::mesh::Mesh& a, const hydro::mesh::Mesh& b) {
  REQUIRE(a.num_cells() == b.num_cells());
  const auto centroids = [](const hydro::mesh::Mesh& m) {
    std::vector<Vec3> x(m.num_cells(), Vec3{0.0, 0.0, 0.0});
    for (Index c = 0; c < m.num_cells(); ++c) {
      const hydro::mesh::IndexRange nodes = m.cell_nodes_of(c);
      for (const Index p : nodes) {
        x[c][0] += m.node_x[p] / nodes.size();
        x[c][1] += m.node_y[p] / nodes.size();
        x[c][2] += m.node_z[p] / nodes.size();
      }
    }
    return x;
  };
  const std::vector<Vec3> xa = centroids(a), xb = centroids(b);
  double extent = 0.0;
  for (const Vec3& x : xa) {
    for (const double v : x) extent = std::max(extent, std::abs(v));
  }
  const double tol = 1e-12 * extent;
  std::vector<Index> by_x(b.num_cells());
  for (Index c = 0; c < b.num_cells(); ++c) by_x[c] = c;
  std::sort(by_x.begin(), by_x.end(), [&](Index i, Index j) { return xb[i][0] < xb[j][0]; });
  std::vector<Index> match(a.num_cells(), -1);
  for (Index c = 0; c < a.num_cells(); ++c) {
    auto it = std::lower_bound(by_x.begin(), by_x.end(), xa[c][0] - tol,
                               [&](Index i, double x) { return xb[i][0] < x; });
    int found = 0;
    for (; it != by_x.end() && xb[*it][0] <= xa[c][0] + tol; ++it) {
      if (std::abs(xb[*it][1] - xa[c][1]) <= tol && std::abs(xb[*it][2] - xa[c][2]) <= tol) {
        match[c] = *it;
        ++found;
      }
    }
    INFO("cell " << c);
    REQUIRE(found == 1);
  }
  return match;
}

// For each node of a, the node of b at the same position, bit for bit (both
// producers place a node exactly where the other does).
std::vector<Index> match_nodes(const hydro::mesh::Mesh& a, const hydro::mesh::Mesh& b) {
  REQUIRE(a.num_nodes() == b.num_nodes());
  std::map<Vec3, Index> at;
  for (Index p = 0; p < b.num_nodes(); ++p) at[{b.node_x[p], b.node_y[p], b.node_z[p]}] = p;
  std::vector<Index> match(a.num_nodes());
  for (Index p = 0; p < a.num_nodes(); ++p) {
    const auto it = at.find({a.node_x[p], a.node_y[p], a.node_z[p]});
    REQUIRE(it != at.end());
    match[p] = it->second;
  }
  return match;
}

// The deck's mesh, and the structured generator's of the same box (Task 34:
// tests that address cells by structured position, i + nx (j + ny k), read
// the deck's cell match[c], whichever producer it names).
struct StructuredOrder {
  std::vector<Index> cells;  // cells[structured cell] = the deck's cell
  std::vector<Index> nodes;  // likewise for nodes
};
StructuredOrder structured_order(const json& deck) {
  const Deck d = parse_deck(deck.dump());
  Deck structured = d;
  structured.producer = hydro::io::MeshProducer::Structured;
  const hydro::mesh::Mesh a = hydro::app::initial_mesh(structured);
  const hydro::mesh::Mesh b = hydro::app::initial_mesh(d);
  return {match_cells(a, b), match_nodes(a, b)};
}

}  // namespace

TEST_CASE("parse_deck: a valid deck, with defaults", "[io]") {
  const Deck d = parse_deck(small_deck().dump());
  CHECK(d.mesh.nx == 4);
  CHECK(d.mesh.ny == 1);
  CHECK(d.mesh.nz == 1);
  CHECK(d.producer == hydro::io::MeshProducer::Structured);
  CHECK(d.mesh.x_max == 1.0);
  CHECK(d.mesh.z_max == 0.25);
  CHECK(d.gamma == 1.4);
  CHECK(d.boundaries[0].type == BoundaryType::Symmetry);
  CHECK(d.boundaries[1].type == BoundaryType::Outflow);
  CHECK(d.background.density == 0.125);
  CHECK(d.background.velocity == hydro::io::Vec3{0.0, 0.0, 0.0});
  REQUIRE(d.regions.size() == 1);
  CHECK(d.regions[0].max == hydro::io::Vec3{0.5, 1.0, 1.0});
  CHECK(d.regions[0].state.velocity == hydro::io::Vec3{0.5, 0.0, 0.0});
  CHECK(d.t_end == 0.2);
  CHECK(std::isinf(d.dt_initial));
  CHECK(d.timestep.cfl == 0.25);
  CHECK(d.timestep.max_growth == 1.01);
  CHECK(d.output.empty());
  CHECK(d.log_every == 100);
  CHECK(d.warnings.empty());

  json j = small_deck();
  j["time"]["dt_initial"] = 1e-4;
  j["time"]["cfl"] = 0.4;
  j["time"]["max_steps"] = 10;
  j["output"] = {{"path", "out.json"}, {"log_every", 0}};
  const Deck e = parse_deck(j.dump());
  CHECK(e.dt_initial == 1e-4);
  CHECK(e.timestep.cfl == 0.4);
  CHECK(e.max_steps == 10);
  CHECK(e.output == "out.json");
  CHECK(e.log_every == 0);

  j = small_deck();
  j["mesh"]["producer"] = "forest";
  CHECK(parse_deck(j.dump()).producer == hydro::io::MeshProducer::Forest);
  j["mesh"]["producer"] = "structured";
  CHECK(parse_deck(j.dump()).producer == hydro::io::MeshProducer::Structured);
}

TEST_CASE("parse_deck: rejects bad decks, naming the key", "[io]") {
  CHECK_THROWS_WITH(parse_deck("{not json"), ContainsSubstring("invalid JSON"));
  json j = small_deck();
  j["time"]["t_ned"] = 0.2;
  check_rejected(j, "time.t_ned: unknown key");
  j = small_deck();
  j.erase("eos");
  check_rejected(j, "deck.eos: missing");
  j = small_deck();
  j["boundaries"].erase("z_max");
  check_rejected(j, "boundaries.z_max: missing");
  j = small_deck();
  j["boundaries"]["y_min"] = "periodic";
  check_rejected(j, "boundaries.y_min");
  j = small_deck();
  j["eos"]["type"] = "stiffened_gas";
  check_rejected(j, "eos.type");
  j = small_deck();
  j["mesh"]["cells"] = {4, 0, 1};
  check_rejected(j, "mesh.cells");
  j = small_deck();
  j["mesh"]["cells"] = {4.5, 1, 1};
  check_rejected(j, "mesh.cells[0]: expected an integer");
  j = small_deck();
  j["mesh"]["max"] = {1, 0, 0.25};
  check_rejected(j, "mesh.max");
  j = small_deck();
  j["initial"]["regions"][0]["density"] = -1;
  check_rejected(j, "initial.regions[0].density");
  j = small_deck();
  j["initial"]["background"]["pressure"] = "1";
  check_rejected(j, "initial.background.pressure: expected a number");
  j = small_deck();
  j["time"]["max_growth"] = 0.9;
  check_rejected(j, "time.max_growth");
  j = small_deck();
  j["mesh"]["producer"] = "octree";
  check_rejected(j, "mesh.producer: expected \"structured\" or \"forest\"");
  // The forest has no polar axis (decisions.md, "The hand-rolled mesh").
  j = small_deck();
  j["mesh"]["mapping"] = "polar";
  j["mesh"]["max"] = {1, 90, 0.25};
  CHECK_NOTHROW(parse_deck(j.dump()));
  j["mesh"]["producer"] = "forest";
  check_rejected(j, "mesh.producer: \"forest\" cannot mesh a polar axis");
}

TEST_CASE("parse_deck: piston boundaries and the Saltzman perturbation", "[io]") {
  json j = small_deck();
  j["boundaries"]["x_min"] = {{"type", "piston"}, {"velocity", {1.0, 0.0, 0.0}}};
  j["mesh"]["perturbation"] = "saltzman";
  const Deck d = parse_deck(j.dump());
  CHECK(d.boundaries[0].type == BoundaryType::Piston);
  CHECK(d.boundaries[0].velocity == hydro::io::Vec3{1.0, 0.0, 0.0});
  CHECK(d.boundaries[1].type == BoundaryType::Outflow);
  CHECK(d.perturbation == hydro::io::MeshPerturbation::Saltzman);
  CHECK(parse_deck(small_deck().dump()).perturbation == hydro::io::MeshPerturbation::None);

  // initial_state applies the skew: node (i, j) = (2, 0) of the 4x1 mesh of
  // [0,1]x[0,0.25] moves by 0.25 sin(pi/2).
  const HydroState s = hydro::app::initial_state(d);
  CHECK_THAT(s.mesh.node_x[2], WithinAbs(0.75, 1e-15));
  CHECK_THAT(s.mesh.node_x[5 + 2], WithinAbs(0.5, 1e-15));

  json bad = j;
  bad["boundaries"]["x_min"].erase("velocity");
  check_rejected(bad, "boundaries.x_min.velocity: missing");
  bad = j;
  bad["boundaries"]["x_min"]["type"] = "symmetry";
  check_rejected(bad, "boundaries.x_min.type");
  bad = j;
  bad["boundaries"]["x_min"]["speed"] = 1.0;
  check_rejected(bad, "boundaries.x_min.speed: unknown key");
  bad = j;
  bad["boundaries"]["x_max"] = 3;
  check_rejected(bad, "boundaries.x_max: expected a string or an object");
  bad = j;
  bad["mesh"]["perturbation"] = "random";
  check_rejected(bad, "mesh.perturbation");
}

TEST_CASE("parse_deck: pressure boundaries, constant or Kidder's law", "[io]") {
  json j = small_deck();
  j["boundaries"]["x_min"] = {{"type", "pressure"}, {"value", 2.5}};
  j["boundaries"]["x_max"] = {
      {"type", "pressure"}, {"law", "kidder"}, {"p0", 3.0}, {"t_focus", 0.5}};
  const Deck d = parse_deck(j.dump());
  CHECK(d.boundaries[0].type == BoundaryType::Pressure);
  CHECK(d.boundaries[0].pressure == 2.5);
  CHECK(!d.boundaries[0].pressure_law);
  CHECK(d.boundaries[1].type == BoundaryType::Pressure);
  REQUIRE(d.boundaries[1].pressure_law);
  // The law's gamma is the gas's, 1.4: P* = 3 (1 - (t / 0.5)^2)^(-3.5).
  const auto now = hydro::bc::at_time(d.boundaries, 0.25);
  CHECK(now[0].pressure == 2.5);
  CHECK_THAT(now[1].pressure, WithinRel(3.0 * std::pow(0.75, -3.5), 1e-14));

  json bad = j;
  bad["boundaries"]["x_min"]["law"] = "kidder";
  check_rejected(bad, "boundaries.x_min: expected exactly one of \"value\" and \"law\"");
  bad = j;
  bad["boundaries"]["x_min"].erase("value");
  check_rejected(bad, "boundaries.x_min: expected exactly one of");
  bad = j;
  bad["boundaries"]["x_min"]["value"] = -1.0;
  check_rejected(bad, "boundaries.x_min.value: must be >= 0");
  bad = j;
  bad["boundaries"]["x_min"]["t_focus"] = 1.0;
  check_rejected(bad, "boundaries.x_min: \"p0\" and \"t_focus\" belong to a law");
  bad = j;
  bad["boundaries"]["x_min"]["velocity"] = {0, 0, 0};
  check_rejected(bad, "boundaries.x_min.velocity: unknown key");
  bad = j;
  bad["boundaries"]["x_max"]["law"] = "linear";
  check_rejected(bad, "boundaries.x_max.law: only \"kidder\"");
  bad = j;
  bad["boundaries"]["x_max"].erase("t_focus");
  check_rejected(bad, "boundaries.x_max.t_focus: missing");
  bad = j;
  bad["boundaries"]["x_max"]["t_focus"] = 0.0;
  check_rejected(bad, "boundaries.x_max.t_focus: must be > 0");
  bad = j;
  bad["boundaries"]["x_max"]["p0"] = -2.0;
  check_rejected(bad, "boundaries.x_max.p0: must be >= 0");
  bad = j;
  bad["boundaries"]["x_max"]["type"] = "inflow";
  check_rejected(bad, "boundaries.x_max.type");
}

TEST_CASE("run: the steps see the time, through a pressure law", "[app]") {
  // A gas at rest at P = 1 with Kidder's law on x_max, t_focus inside the
  // run: the law throws from the first stage evaluated at t >= t_focus. With
  // dt_initial = 0.01 and the 1.01 growth limit the steps are 0.0101, then
  // 0.010201; t_focus = 0.015. Order 1 evaluates the law at t^n only and
  // fails at step 3 (from t = 0.020301); order 2 also at t^n + dt, so it
  // fails at step 2 (from t = 0.0101, its corrector at 0.020301).
  json j = small_deck();
  j["initial"] = {{"background", {{"density", 1.0}, {"pressure", 1.0}}}};
  j["boundaries"]["x_max"] = {
      {"type", "pressure"}, {"law", "kidder"}, {"p0", 1.0}, {"t_focus", 0.015}};
  j["time"]["dt_initial"] = 0.01;
  std::ostringstream log;
  CHECK_THROWS_WITH(hydro::app::run(parse_deck(j.dump()), log),
                    ContainsSubstring("step 3 from t = 0.020301 ") &&
                        ContainsSubstring("kidder_pressure: t = 0.020301 "));
  j["scheme"] = {{"order", 2}};
  CHECK_THROWS_WITH(hydro::app::run(parse_deck(j.dump()), log),
                    ContainsSubstring("step 2 from t = 0.0101 ") &&
                        ContainsSubstring("kidder_pressure: t = 0.020301 "));
}

TEST_CASE("parse_deck: x_segments grade the mesh in x", "[io]") {
  json j = small_deck();
  j["mesh"]["x_segments"] = {{0.0, 0.5, 1}, {0.5, 1.0, 3}};
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.mesh.x_nodes.size() == 5);
  CHECK(d.mesh.x_nodes[0] == 0.0);
  CHECK(d.mesh.x_nodes[1] == 0.5);
  CHECK_THAT(d.mesh.x_nodes[2], WithinAbs(2.0 / 3.0, 1e-15));
  CHECK_THAT(d.mesh.x_nodes[3], WithinAbs(5.0 / 6.0, 1e-15));
  CHECK(d.mesh.x_nodes[4] == 1.0);
  // The finest x cell (1/6) is narrower than the slab (0.25): no warning.
  CHECK(d.warnings.empty());

  // Cells take their region by centroid on the graded mesh: only cell 0
  // (x in [0, 0.5]) is in the left state.
  const HydroState s = hydro::app::initial_state(d);
  REQUIRE(s.mesh.num_cells() == 4);
  CHECK_THAT(s.mass[0], WithinRel(1.0 * 0.5 * 0.0625, 1e-14));
  CHECK_THAT(s.mass[1], WithinRel(0.125 * (1.0 / 6.0) * 0.0625, 1e-14));

  // One segment over the box is the uniform mesh.
  j["mesh"]["x_segments"] = {{0.0, 1.0, 4}};
  const auto one = parse_deck(j.dump()).mesh.x_nodes;
  for (std::size_t i = 0; i < one.size(); ++i) CHECK_THAT(one[i], WithinAbs(0.25 * i, 1e-15));
  // Without the key, no x_nodes: the mesh generator's uniform path.
  CHECK(parse_deck(small_deck().dump()).mesh.x_nodes.empty());

  auto rejected = [&](const json& segments, const std::string& message) {
    json bad = small_deck();
    bad["mesh"]["x_segments"] = segments;
    check_rejected(bad, message);
  };
  rejected(json::array(), "mesh.x_segments: expected a non-empty array");
  rejected({{0.0, 0.5, 1}, {0.5, 1.0, 2}}, "add up to mesh.cells[0]");
  rejected({{0.0, 0.5, 1}, {0.6, 1.0, 3}}, "x_segments[1][0]: must equal the previous x1");
  rejected({{0.1, 1.0, 4}}, "x_segments[0][0]: must equal mesh.min[0]");
  rejected({{0.0, 0.9, 4}}, "the last x1 must equal mesh.max[0]");
  rejected({{0.0, 0.5, 0}, {0.5, 1.0, 4}}, "x_segments[0][2]: must be >= 1");
  rejected({{0.0, 0.5, 1.5}, {0.5, 1.0, 3}}, "x_segments[0][2]: expected an integer");
  rejected({{0.0, 1.0}}, "x_segments[0]: expected [x0, x1, n]");
  rejected({{0.0, 0.0, 1}, {0.0, 1.0, 3}}, "x1 must exceed x0");
  json skewed = small_deck();
  skewed["mesh"]["perturbation"] = "saltzman";
  skewed["mesh"]["x_segments"] = {{0.0, 1.0, 4}};
  check_rejected(skewed, "cannot be combined with mesh.perturbation");
}

TEST_CASE("run: a uniform state at rest stays at rest on a graded mesh", "[app]") {
  // 6x1x1 with cells from 0.01 to 0.5 wide, walls everywhere: the nodal
  // pressures balance at every node, whatever the neighbors' sizes.
  json j = small_deck();
  j["mesh"]["cells"] = {6, 1, 1};
  j["mesh"]["x_segments"] = {{0.0, 0.02, 2}, {0.02, 0.5, 2}, {0.5, 1.0, 2}};
  j["boundaries"]["x_max"] = "symmetry";
  j["initial"].erase("regions");
  j["time"] = {{"t_end", 0.1}};
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(j.dump()), log);
  CHECK(r.t == 0.1);
  CHECK(r.steps > 5);
  const auto x0 = parse_deck(j.dump()).mesh.x_nodes;
  for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
    INFO("cell " << c);
    CHECK_THAT(r.state.vel_x[c], WithinAbs(0.0, 1e-15));
  }
  for (Index p = 0; p < r.state.mesh.num_nodes(); ++p) {
    CHECK_THAT(r.state.mesh.node_x[p], WithinAbs(x0[p % 7], 1e-15));
  }
}

// A quarter annulus r in [r_min, 1], theta in [0, 90], 6x8x1, one cell of
// 0.05 in z; walls on the radial planes and in z, outflow on the curved
// sides, at rest at P = 1.
json polar_deck(double r_min) {
  json j = small_deck();
  j["mesh"] = {{"cells", {6, 8, 1}}, {"min", {r_min, 0, 0}}, {"max", {1, 90, 0.05}},
               {"mapping", "polar"}};
  j["boundaries"] = {{"x_min", "outflow"}, {"x_max", "outflow"}, {"y_min", "symmetry"},
                     {"y_max", "symmetry"}, {"z_min", "symmetry"}, {"z_max", "symmetry"}};
  j["initial"] = {{"background", {{"density", 1.0}, {"pressure", 1.0}}}};
  j["time"] = {{"t_end", 0.1}};
  return j;
}

TEST_CASE("parse_deck: the polar mapping", "[io]") {
  const Deck d = parse_deck(polar_deck(0.5).dump());
  CHECK(d.mesh.mapping == hydro::mesh::MeshMapping::Polar);
  CHECK(d.mesh.y_max == 90.0);
  // dr = 1/12, arcs of (0.5 + 1/24) pi / 16 = 0.106 at the innermost ring:
  // the 0.05 slab is the thinnest and warns; the box's 90 in y is not a
  // length.
  REQUIRE(d.warnings.size() == 1);
  CHECK_THAT(d.warnings[0], ContainsSubstring("smallest in-plane cell size 0.0833"));
  json thick = polar_deck(0.5);
  thick["mesh"]["max"] = {1, 90, 0.09};
  CHECK(parse_deck(thick.dump()).warnings.empty());
  // On the axis (dr = 1/6) the innermost arcs are short, 1/12 pi / 16 =
  // 0.0164.
  json axis = polar_deck(0.0);
  axis["mesh"]["max"] = {1, 90, 0.02};
  CHECK(parse_deck(axis.dump()).warnings.empty());
  axis["mesh"]["max"] = {1, 90, 0.01};
  REQUIRE(parse_deck(axis.dump()).warnings.size() == 1);
  CHECK_THAT(parse_deck(axis.dump()).warnings[0], ContainsSubstring("0.0163625"));

  json cartesian = small_deck();
  cartesian["mesh"]["mapping"] = "cartesian";
  CHECK(parse_deck(cartesian.dump()).mesh.mapping == hydro::mesh::MeshMapping::Cartesian);
  CHECK(parse_deck(small_deck().dump()).mesh.mapping == hydro::mesh::MeshMapping::Cartesian);

  auto rejected = [&](const char* key, const json& value, const std::string& message) {
    json bad = polar_deck(0.5);
    bad["mesh"][key] = value;
    check_rejected(bad, message);
  };
  rejected("mapping", "spherical", "mesh.mapping: expected \"cartesian\" or \"polar\"");
  rejected("mapping", 1, "mesh.mapping: expected a string");
  rejected("min", {-0.1, 0, 0}, "mesh.min[0]: polar: r must be >= 0");
  rejected("max", {1, 200, 0.05}, "mesh.max[1]: polar: theta may span at most 180");
  json one = polar_deck(0.5);
  one["mesh"]["cells"] = {6, 1, 1};
  one["mesh"]["max"] = {1, 180, 0.05};
  check_rejected(one, "mesh.cells[1]: polar: each cell must span less than 180");
  rejected("perturbation", "saltzman", "cannot be combined with mesh.perturbation");
}

TEST_CASE("run: a uniform state at rest stays at rest on a polar mesh", "[app]") {
  // Walls on the planes, outflow on the curved sides (the inner one absent on
  // the axis), both orders. On the axis the cells are triangular prisms with
  // zero-area x_min faces; nothing there may produce a NaN.
  for (const double r_min : {0.5, 0.0}) {
    for (const int order : {1, 2}) {
      INFO("r_min = " << r_min << ", order " << order);
      json j = polar_deck(r_min);
      j["scheme"] = {{"order", order}};
      const Deck d = parse_deck(j.dump());
      const HydroState s0 = hydro::app::initial_state(d);
      std::ostringstream log;
      const auto r = hydro::app::run(d, log);
      CHECK(r.t == 0.1);
      CHECK(r.steps > 5);
      const auto& m = r.state.mesh;
      CHECK(m.num_nodes() == s0.mesh.num_nodes());
      for (Index c = 0; c < m.num_cells(); ++c) {
        INFO("cell " << c);
        CHECK(std::isfinite(r.state.total_energy[c]));
        CHECK_THAT(r.state.vel_x[c], WithinAbs(0.0, 1e-14));
        CHECK_THAT(r.state.vel_y[c], WithinAbs(0.0, 1e-14));
        CHECK_THAT(r.state.vel_z[c], WithinAbs(0.0, 1e-14));
      }
      for (Index p = 0; p < m.num_nodes(); ++p) {
        INFO("node " << p);
        CHECK_THAT(m.node_x[p], WithinAbs(s0.mesh.node_x[p], 1e-14));
        CHECK_THAT(m.node_y[p], WithinAbs(s0.mesh.node_y[p], 1e-14));
      }
      const auto faces = hydro::lagrangian::cell_face_vectors(m);
      const auto faces0 = hydro::lagrangian::cell_face_vectors(s0.mesh);
      for (Index c = 0; c < m.num_cells(); ++c) {
        const double v = hydro::lagrangian::cell_volume(m, c, faces);
        CHECK(v > 0.0);
        CHECK_THAT(v, WithinRel(hydro::lagrangian::cell_volume(s0.mesh, c, faces0), 1e-12));
      }
    }
  }
  // The axis node stays exactly on the axis.
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(polar_deck(0.0).dump()), log);
  CHECK(r.state.mesh.node_x[0] == 0.0);
  CHECK(r.state.mesh.node_y[0] == 0.0);
}

TEST_CASE("parse_deck: the scheme block", "[io]") {
  using hydro::lagrangian::Limiter;
  const Deck d = parse_deck(small_deck().dump());
  CHECK(d.scheme.order == 1);
  CHECK(d.scheme.limiter == Limiter::SpV);

  json j = small_deck();
  j["scheme"] = {{"order", 2}, {"limiter", "none"}};
  const Deck e = parse_deck(j.dump());
  CHECK(e.scheme.order == 2);
  CHECK(e.scheme.limiter == Limiter::None);
  j["scheme"] = {{"order", 2}, {"limiter", "sp-v"}};
  CHECK(parse_deck(j.dump()).scheme.limiter == Limiter::SpV);
  j["scheme"] = json::object();
  CHECK(parse_deck(j.dump()).scheme.order == 1);

  j["scheme"] = {{"order", 3}};
  check_rejected(j, "scheme.order: must be 1 or 2");
  j["scheme"] = {{"order", 2.0}};
  check_rejected(j, "scheme.order: expected an integer");
  j["scheme"] = {{"limiter", "minmod"}};
  check_rejected(j, "scheme.limiter");
  j["scheme"] = {{"limiter", "mm"}};  // removed in Task 24b
  check_rejected(j, "scheme.limiter");
  j["scheme"] = {{"limiter", "sp-v-split"}};  // removed in Task 43
  check_rejected(j, "scheme.limiter");
  j["scheme"] = {{"oder", 2}};
  check_rejected(j, "scheme.oder: unknown key");
  j["scheme"] = 2;
  check_rejected(j, "scheme: expected an object");
}

TEST_CASE("parse_deck: the ale block", "[io]") {
  using hydro::io::AleMode;
  const Deck d = parse_deck(small_deck().dump());
  CHECK(d.ale.mode == AleMode::Lagrange);
  CHECK(d.ale.remap_order == 2);

  json j = small_deck();
  j["ale"] = {{"mode", "euler"}};
  const Deck e = parse_deck(j.dump());
  CHECK(e.ale.mode == AleMode::Euler);
  CHECK(e.ale.remap_order == 2);
  j["ale"] = {{"mode", "euler"}, {"remap_order", 1}};
  CHECK(parse_deck(j.dump()).ale.remap_order == 1);
  j["ale"] = {{"mode", "lagrange"}};
  CHECK(parse_deck(j.dump()).ale.mode == AleMode::Lagrange);

  j["ale"] = {{"mode", "ale"}};
  check_rejected(j, "ale.mode: expected \"lagrange\" or \"euler\"");
  j["ale"] = {{"remap_order", 3}};
  check_rejected(j, "ale.remap_order: must be 1 or 2");
  j["ale"] = {{"order", 2}};
  check_rejected(j, "ale.order: unknown key");
  j["ale"] = "euler";
  check_rejected(j, "ale: expected an object");
  // A piston moves the boundary off the initial mesh's.
  j["ale"] = {{"mode", "euler"}};
  j["boundaries"]["x_min"] = {{"type", "piston"}, {"velocity", {1.0, 0.0, 0.0}}};
  check_rejected(j, "ale.mode: \"euler\" takes no piston boundary");
  j["ale"] = {{"mode", "lagrange"}};
  CHECK_NOTHROW(parse_deck(j.dump()));
}

TEST_CASE("parse_deck: the amr block", "[io]") {
  json j = small_deck();
  CHECK_FALSE(parse_deck(j.dump()).amr.has_value());
  j["mesh"]["producer"] = "forest";
  j["amr"] = json::parse(R"({"regions": [{"min": [0, 0, 0], "max": [0.5, 1, 1], "level": 1}]})");
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.amr.has_value());
  CHECK(d.amr->stride == 10);
  CHECK(d.amr->remap_order == 2);
  REQUIRE(d.amr->regions.size() == 1);
  CHECK(d.amr->regions[0].level == 1);
  CHECK(d.amr->regions[0].from == 0.0);
  CHECK(std::isinf(d.amr->regions[0].until));
  j["amr"]["stride"] = 3;
  j["amr"]["remap_order"] = 1;
  j["amr"]["regions"][0]["from"] = 0.1;
  j["amr"]["regions"][0]["until"] = 0.2;
  const Deck e = parse_deck(j.dump());
  CHECK(e.amr->stride == 3);
  CHECK(e.amr->remap_order == 1);
  CHECK(e.amr->regions[0].from == 0.1);
  CHECK(e.amr->regions[0].until == 0.2);

  json bad = j;
  bad["amr"]["regions"][0]["until"] = 0.1;
  check_rejected(bad, "amr.regions[0].until: must exceed from");
  bad = j;
  bad["amr"]["regions"][0]["level"] = -1;
  check_rejected(bad, "amr.regions[0].level: must be in [0, 18]");
  bad = j;
  bad["amr"]["stride"] = 0;
  check_rejected(bad, "amr.stride: must be >= 1");
  bad = j;
  bad["amr"]["remap_order"] = 3;
  check_rejected(bad, "amr.remap_order: must be 1 or 2");
  bad = j;
  bad["amr"]["regions"] = json::array();
  check_rejected(bad, "amr.regions: expected a non-empty array of boxes");
  bad = j;
  bad["amr"]["criterion"] = {{"type", "ao2"}, {"threshold", 0.02}, {"max_level", 2}};
  check_rejected(bad, "amr: needs exactly one of \"regions\" and \"criterion\"");
  bad["amr"].erase("regions");
  bad["amr"].erase("criterion");
  check_rejected(bad, "amr: needs exactly one of \"regions\" and \"criterion\"");
  bad = j;
  bad["mesh"]["producer"] = "structured";
  check_rejected(bad, "amr: needs mesh.producer \"forest\"");
  // Task 39: Euler-AMR.
  json euler = j;
  euler["ale"] = {{"mode", "euler"}};
  const Deck f = parse_deck(euler.dump());
  CHECK(f.ale.mode == hydro::io::AleMode::Euler);
  REQUIRE(f.amr.has_value());
  CHECK(f.amr->stride == 3);
}

TEST_CASE("parse_deck: the amr criterion", "[io]") {
  using hydro::io::AmrCriterionType;
  json j = small_deck();
  j["mesh"]["producer"] = "forest";
  j["amr"] = json::parse(
      R"({"criterion": {"type": "ao2", "threshold": 0.02, "max_level": 2}})");
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.amr.has_value());
  CHECK(d.amr->regions.empty());
  REQUIRE(d.amr->criterion.has_value());
  CHECK(d.amr->criterion->type == AmrCriterionType::Ao2);
  CHECK(d.amr->criterion->threshold == 0.02);
  CHECK(d.amr->criterion->coarsen_ratio == 0.2);
  CHECK(d.amr->criterion->max_level == 2);
  CHECK(d.amr->criterion->buffer == 1);
  j["amr"]["criterion"] = json::parse(R"({"type": "adiff", "threshold": 0.05, "max_level": 3,
                                          "coarsen_ratio": 0.25, "buffer": 0})");
  const Deck e = parse_deck(j.dump());
  CHECK(e.amr->criterion->type == AmrCriterionType::Adiff);
  CHECK(e.amr->criterion->threshold == 0.05);
  CHECK(e.amr->criterion->coarsen_ratio == 0.25);
  CHECK(e.amr->criterion->max_level == 3);
  CHECK(e.amr->criterion->buffer == 0);

  json bad = j;
  bad["amr"]["criterion"]["type"] = "richardson";
  check_rejected(bad, "amr.criterion.type: expected \"adiff\" or \"ao2\"");
  bad = j;
  bad["amr"]["criterion"]["threshold"] = 0;
  check_rejected(bad, "amr.criterion.threshold: must be > 0");
  bad = j;
  bad["amr"]["criterion"].erase("threshold");
  check_rejected(bad, "amr.criterion.threshold: missing");
  bad = j;
  bad["amr"]["criterion"]["coarsen_ratio"] = 1.0;
  check_rejected(bad, "amr.criterion.coarsen_ratio: must be in [0, 1)");
  bad = j;
  bad["amr"]["criterion"]["max_level"] = 0;
  check_rejected(bad, "amr.criterion.max_level: must be in [1, 18]");
  bad = j;
  bad["amr"]["criterion"]["buffer"] = -1;
  check_rejected(bad, "amr.criterion.buffer: must be >= 0");
  bad = j;
  bad["amr"]["criterion"]["eps_T"] = 0.2;
  check_rejected(bad, "amr.criterion.eps_T: unknown key");
}

// Task 37: static regions refine a uniform state at rest, then let it
// coarsen back. Every regrid keeps it uniform and at rest (to round-off), and
// the mesh ends as it began, at both orders of the scheme and of the remap.
TEST_CASE("run: AMR refines and coarsens a uniform state at rest, which stays so", "[app]") {
  json j = json::parse(R"({
    "mesh": {"producer": "forest", "cells": [8, 2, 1], "min": [0, 0, 0], "max": [1, 0.25, 0.125]},
    "eos": {"type": "ideal_gas", "gamma": 1.4},
    "boundaries": {"x_min": "symmetry", "x_max": "symmetry", "y_min": "symmetry",
                   "y_max": "symmetry", "z_min": "symmetry", "z_max": "symmetry"},
    "initial": {"background": {"density": 1.0, "pressure": 1.0}},
    "time": {"t_end": 0.6},
    "amr": {"stride": 1, "regions": [
      {"min": [0.2, -1, -1], "max": [0.7, 1, 1], "level": 1, "until": 0.2},
      {"min": [0.4, -1, -1], "max": [0.5, 1, 1], "level": 2, "from": 0.05, "until": 0.2}]},
    "output": {"log_every": 0}
  })");
  for (const int order : {1, 2}) {
    INFO("order " << order);
    j["scheme"] = {{"order", order}};
    j["amr"]["remap_order"] = order;
    std::ostringstream log;
    const Deck deck = parse_deck(j.dump());
    const hydro::app::RunResult r = hydro::app::run(deck, log);
    CHECK(r.regrids >= 4);
    CHECK(r.amr_refined > 0);
    CHECK(r.amr_coarsened == r.amr_refined);
    CHECK(r.amr_refused == 0);
    CHECK_THAT(log.str(), ContainsSubstring(" regrids ("));
    const HydroState start = hydro::app::initial_state(deck);
    REQUIRE(r.state.mesh.num_cells() == start.mesh.num_cells());
    const auto faces = hydro::lagrangian::cell_face_vectors(r.state.mesh);
    for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
      CHECK_THAT(r.state.mass[c] / hydro::lagrangian::cell_volume(r.state.mesh, c, faces),
                 WithinRel(1.0, 1e-13));
      CHECK(std::abs(r.state.vel_x[c]) < 1e-13);
      CHECK(std::abs(r.state.vel_y[c]) < 1e-13);
      CHECK(std::abs(r.state.vel_z[c]) < 1e-13);
      CHECK_THAT(r.state.total_energy[c], WithinRel(2.5, 1e-13));
    }
  }
  // Probing an AMR run is refused: its ids change.
  std::ostringstream log, probe_out;
  hydro::app::Probes probes;
  probes.cells = {0};
  probes.out = &probe_out;
  CHECK_THROWS_AS(hydro::app::run(parse_deck(j.dump()), log, probes), std::invalid_argument);
}

TEST_CASE("parse_deck: the Taylor-Green profile and source", "[io]") {
  using hydro::io::EnergySourceType;
  const json tg_initial = {{"taylor_green", {{"density", 2.0}, {"c1", 0.5}, {"c2", 3.0}}}};
  json j = small_deck();
  CHECK(!parse_deck(j.dump()).taylor_green);
  CHECK(parse_deck(j.dump()).source == EnergySourceType::None);

  j["initial"] = tg_initial;
  j["source"] = "taylor_green";
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.taylor_green);
  CHECK(d.taylor_green->density == 2.0);
  CHECK(d.taylor_green->c1 == 0.5);
  CHECK(d.taylor_green->c2 == 3.0);
  CHECK(d.source == EnergySourceType::TaylorGreen);

  // Defaults (1, 1, 1), the thesis's constants; the source is optional.
  j["initial"] = {{"taylor_green", json::object()}};
  j.erase("source");
  const Deck e = parse_deck(j.dump());
  REQUIRE(e.taylor_green);
  CHECK(e.taylor_green->density == 1.0);
  CHECK(e.taylor_green->c1 == 1.0);
  CHECK(e.taylor_green->c2 == 1.0);
  CHECK(e.source == EnergySourceType::None);

  j["initial"] = {{"taylor_green", {{"c2", 0.5}}}};
  check_rejected(j, "initial.taylor_green.c2: must exceed density c1^2 / 2");
  j["initial"] = {{"taylor_green", {{"c3", 1.0}}}};
  check_rejected(j, "initial.taylor_green.c3: unknown key");
  j["initial"] = tg_initial;
  j["initial"]["background"] = {{"density", 1.0}, {"pressure", 1.0}};
  check_rejected(j, "initial.taylor_green: excludes background, regions and energy_spike");
  j = small_deck();
  j["source"] = "taylor_green";
  check_rejected(j, "source: \"taylor_green\" needs initial.taylor_green");
  j["initial"] = tg_initial;
  j["source"] = "gravity";
  check_rejected(j, "source: only \"taylor_green\"");
}

TEST_CASE("taylor_green: a steady solution of Euler with the energy source", "[app]") {
  // Appendix B of the thesis, checked by central differences at a few points:
  // momentum, rho (V . grad) V + grad P = 0 (V is divergence free), and total
  // energy, where the source must equal V . grad P / (gamma - 1) (Eq. B.12).
  const hydro::io::TaylorGreen tg{1.3, 0.7, 2.0};
  const double gamma = 5.0 / 3.0, h = 1e-5;
  using hydro::app::taylor_green_pressure;
  using hydro::app::taylor_green_velocity;
  for (const Vec3& x : {Vec3{0.1, 0.2, 0.0}, Vec3{0.63, 0.37, 0.5}, Vec3{0.9, 0.55, 1.0}}) {
    INFO("x = (" << x[0] << ", " << x[1] << ")");
    Vec3 grad_p{}, div_v{};
    std::array<Vec3, 2> dv{};  // dv[d] = dV/dx_d
    for (int d = 0; d < 2; ++d) {
      Vec3 a = x, b = x;
      a[d] += h;
      b[d] -= h;
      grad_p[d] = (taylor_green_pressure(tg, a) - taylor_green_pressure(tg, b)) / (2 * h);
      const Vec3 va = taylor_green_velocity(tg, a), vb = taylor_green_velocity(tg, b);
      for (int i = 0; i < 3; ++i) dv[d][i] = (va[i] - vb[i]) / (2 * h);
      div_v[0] += dv[d][d];
    }
    CHECK_THAT(div_v[0], WithinAbs(0.0, 1e-8));
    const Vec3 v = taylor_green_velocity(tg, x);
    for (int i = 0; i < 2; ++i) {
      const double advection = v[0] * dv[0][i] + v[1] * dv[1][i];
      CHECK_THAT(tg.density * advection + grad_p[i], WithinAbs(0.0, 1e-8));
    }
    const double v_grad_p = v[0] * grad_p[0] + v[1] * grad_p[1];
    CHECK_THAT(hydro::app::taylor_green_source(tg, gamma, x),
               WithinAbs(v_grad_p / (gamma - 1.0), 1e-8));
  }
  CHECK_THAT(taylor_green_pressure(tg, {0.0, 0.0, 0.0}),
             WithinRel(0.25 * 1.3 * 0.49 * 2.0 + 2.0, 1e-15));
}

TEST_CASE("initial_state: the Taylor-Green profile at the cell centroids", "[app]") {
  json j = read_deck_json("taylor_green");
  j["mesh"]["cells"] = {4, 3, 1};
  const Deck deck = parse_deck(j.dump());
  REQUIRE(deck.taylor_green);
  const HydroState s = hydro::app::initial_state(deck);
  const auto centers = hydro::lagrangian::cell_centers(s.mesh);
  REQUIRE(s.mesh.num_cells() == 12);
  for (Index c = 0; c < 12; ++c) {
    INFO("cell " << c);
    const Vec3 v = hydro::app::taylor_green_velocity(*deck.taylor_green, centers[c]);
    const double p = hydro::app::taylor_green_pressure(*deck.taylor_green, centers[c]);
    CHECK_THAT(s.mass[c], WithinRel(1.0 / 12.0, 1e-14));
    CHECK(s.vel_x[c] == v[0]);
    CHECK(s.vel_y[c] == v[1]);
    CHECK(s.vel_z[c] == 0.0);
    CHECK_THAT(s.total_energy[c], WithinRel(p / 0.4 + 0.5 * (v[0] * v[0] + v[1] * v[1]), 1e-14));
  }
}

TEST_CASE("parse_deck: the Kidder shell profile", "[io]") {
  // The shell is the polar mesh's r range; the deck gives the densities.
  const json base = read_deck_json("convergence/kidder_10");
  const Deck d = parse_deck(base.dump());
  REQUIRE(d.kidder);
  CHECK(d.kidder->rho_inner == 1.0);
  CHECK(d.kidder->rho_outer == 2.0);
  CHECK(d.kidder->r_inner == 0.9);
  CHECK(d.kidder->r_outer == 1.0);
  CHECK(!d.taylor_green);
  CHECK(!parse_deck(small_deck().dump()).kidder);

  // Defaults (1, 2), the thesis's densities.
  json j = base;
  j["initial"] = {{"kidder", json::object()}};
  const Deck e = parse_deck(j.dump());
  REQUIRE(e.kidder);
  CHECK(e.kidder->rho_inner == 1.0);
  CHECK(e.kidder->rho_outer == 2.0);

  j["initial"] = {{"kidder", {{"rho_inner", 0.0}}}};
  check_rejected(j, "initial.kidder.rho_inner: must be > 0");
  j["initial"] = {{"kidder", {{"rho_outer", -1.0}}}};
  check_rejected(j, "initial.kidder.rho_outer: must be > 0");
  j["initial"] = {{"kidder", {{"entropy", 1.0}}}};
  check_rejected(j, "initial.kidder.entropy: unknown key");
  j["initial"] = {{"kidder", json::object()}, {"background", {{"density", 1}, {"pressure", 1}}}};
  check_rejected(j, "initial.kidder: excludes background, regions, energy_spike and taylor_green");
  j["initial"] = {{"kidder", json::object()}, {"taylor_green", json::object()}};
  check_rejected(j, "initial.kidder: excludes");
  j = base;
  j["mesh"].erase("mapping");
  check_rejected(j, "initial.kidder: needs mesh.mapping \"polar\"");
  j = base;
  j["mesh"]["min"] = {0.0, 0.0, 0.0};
  j["mesh"]["producer"] = "structured";  // the forest rejects the axis first
  check_rejected(j, "initial.kidder: needs an inner radius mesh.min[0] > 0");
}

TEST_CASE("parse_deck: Kidder's shell on the eighth shell", "[io]") {
  // The spherical shell between the layout's spheres, r = |x|; the polar
  // mesh's stays cylindrical.
  CHECK(parse_deck(read_deck_json("convergence/kidder_10").dump()).kidder->dim == 2);
  for (const int n : {10, 20, 40}) {
    const Deck d = parse_deck(read_deck_json("spherical/kidder_shell_" + std::to_string(n)).dump());
    REQUIRE(d.kidder);
    CHECK(d.kidder->dim == 3);
    CHECK(d.kidder->rho_inner == 1.0);
    CHECK(d.kidder->rho_outer == 2.0);
    CHECK(d.kidder->r_inner == 0.9);
    CHECK(d.kidder->r_outer == 1.0);
    REQUIRE(d.layout);
    CHECK(d.layout->type == hydro::io::LayoutType::EighthShell);
    CHECK(d.layout->cells == n);
    // The deck's constants are the closed form's (thesis Eqs. 3.12-3.14).
    CHECK(d.gamma == 5.0 / 3.0);
    const double t_focus = hydro::app::kidder_focus_time(*d.kidder, d.gamma);
    CHECK_THAT(d.t_end, WithinRel(0.5 * std::sqrt(3.0) * t_focus, 1e-15));
    CHECK_THAT(d.boundaries[hydro::io::kLayoutInner].pressure_law(d.t_end),
               WithinRel(std::pow(0.5, -5.0), 1e-13));
    CHECK_THAT(d.boundaries[hydro::io::kLayoutOuter].pressure_law(d.t_end),
               WithinRel(std::pow(2.0, 5.0 / 3.0) * std::pow(0.5, -5.0), 1e-13));
  }
}

TEST_CASE("kidder: the initial profile and the exact solution", "[app]") {
  using hydro::app::kidder_density;
  using hydro::app::kidder_exact_density;
  using hydro::app::kidder_focus_time;
  using hydro::app::kidder_h;
  const hydro::io::Kidder k{1.0, 2.0, 0.9, 1.0};
  // Thesis Eq. 3.10: rho^(gamma-1) is linear in r^2 between the end values.
  for (const double gamma : {2.0, 5.0 / 3.0}) {
    INFO("gamma = " << gamma);
    CHECK_THAT(kidder_density(k, gamma, 0.9), WithinRel(1.0, 1e-14));
    CHECK_THAT(kidder_density(k, gamma, 1.0), WithinRel(2.0, 1e-14));
    const double mid = std::sqrt(0.5 * (0.81 + 1.0));
    CHECK_THAT(std::pow(kidder_density(k, gamma, mid), gamma - 1.0),
               WithinRel(0.5 * (1.0 + std::pow(2.0, gamma - 1.0)), 1e-14));
  }
  // Eq. 3.12: the thesis's 3D value at gamma = 5/3, and ours (2D, gamma = 2,
  // decisions.md): sqrt(0.19 / 4). The thesis truncates 0.2543457.
  CHECK_THAT(kidder_focus_time(k, 5.0 / 3.0), WithinAbs(0.254345, 1e-6));
  CHECK_THAT(kidder_focus_time(k, 2.0), WithinRel(std::sqrt(0.0475), 1e-14));
  // Eq. 3.11: h = 1/2 at tau_1 = sqrt(3)/2 t_foc.
  const double tf = kidder_focus_time(k, 2.0);
  CHECK(kidder_h(0.0, tf) == 1.0);
  CHECK_THAT(kidder_h(0.5 * std::sqrt(3.0) * tf, tf), WithinRel(0.5, 1e-14));
  // R = h r: the density at time t is h^-2 the initial density at R / h
  // (2D), and at t = 0 the profile itself.
  CHECK(kidder_exact_density(k, 2.0, 0.0, 0.95) == kidder_density(k, 2.0, 0.95));
  const double t1 = 0.5 * std::sqrt(3.0) * tf;
  CHECK_THAT(kidder_exact_density(k, 2.0, t1, 0.45), WithinRel(4.0, 1e-13));
  CHECK_THAT(kidder_exact_density(k, 2.0, t1, 0.5), WithinRel(8.0, 1e-13));
  // The motion is a homothety of an isentropic (P = rho^gamma) gas, and the
  // pressure on the shell's surfaces is the boundary law (bc.hpp): P0(r_b)
  // h^(-2 gamma / (gamma - 1)) = 2^2 x 2^4 = 64 at the outer surface.
  const double p_out = std::pow(kidder_exact_density(k, 2.0, t1, 0.5), 2.0);
  CHECK_THAT(p_out, WithinRel(hydro::bc::kidder_pressure(4.0, tf, 2.0)(t1), 1e-13));
  // Mass in the shell: the integral of rho 2 pi r dr is the same at t1.
  auto mass = [&](double t, double h) {
    const int n = 20000;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      const double r = h * (0.9 + 0.1 * (i + 0.5) / n);
      sum += kidder_exact_density(k, 2.0, t, r) * r * h * 0.1 / n;
    }
    return sum;
  };
  CHECK_THAT(mass(t1, 0.5), WithinRel(mass(0.0, 1.0), 1e-12));

  // The spherical shell, gamma = 5/3: h^-3 the initial density at R / h, the
  // boundary law's pressure on its surfaces and the integral of rho r^2 dr
  // kept.
  const hydro::io::Kidder k3{1.0, 2.0, 0.9, 1.0, 3};
  const double g3 = 5.0 / 3.0, tf3 = kidder_focus_time(k3, g3);
  const double t3 = 0.5 * std::sqrt(3.0) * tf3;
  CHECK(kidder_exact_density(k3, g3, 0.0, 0.95) == kidder_density(k3, g3, 0.95));
  CHECK_THAT(kidder_exact_density(k3, g3, t3, 0.45), WithinRel(8.0, 1e-13));
  CHECK_THAT(kidder_exact_density(k3, g3, t3, 0.5), WithinRel(16.0, 1e-13));
  CHECK_THAT(std::pow(kidder_exact_density(k3, g3, t3, 0.5), g3),
             WithinRel(hydro::bc::kidder_pressure(std::pow(2.0, g3), tf3, g3)(t3), 1e-13));
  auto mass3 = [&](double t, double h) {
    const int n = 20000;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      const double r = h * (0.9 + 0.1 * (i + 0.5) / n);
      sum += kidder_exact_density(k3, g3, t, r) * r * r * h * 0.1 / n;
    }
    return sum;
  };
  CHECK_THAT(mass3(t3, 0.5), WithinRel(mass3(0.0, 1.0), 1e-12));
}

TEST_CASE("initial_state: the Kidder profile at the cell centroids", "[app]") {
  json j = read_deck_json("convergence/kidder_10");
  j["mesh"]["cells"] = {3, 4, 1};
  const Deck deck = parse_deck(j.dump());
  REQUIRE(deck.kidder);
  const HydroState s = hydro::app::initial_state(deck);
  const auto centers = hydro::lagrangian::cell_centers(s.mesh);
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  REQUIRE(s.mesh.num_cells() == 12);
  for (Index c = 0; c < 12; ++c) {
    INFO("cell " << c);
    const double rho =
        hydro::app::kidder_density(*deck.kidder, 2.0, std::hypot(centers[c][0], centers[c][1]));
    CHECK_THAT(s.mass[c] / hydro::lagrangian::cell_volume(s.mesh, c, faces),
               WithinRel(rho, 1e-14));
    CHECK(s.vel_x[c] == 0.0);
    CHECK(s.vel_y[c] == 0.0);
    CHECK(s.vel_z[c] == 0.0);
    // P = rho^gamma (eta = 1), so eps = rho^(gamma - 1) / (gamma - 1) = rho.
    CHECK_THAT(s.total_energy[c], WithinRel(rho, 1e-14));
  }
}

TEST_CASE("initial_state: Kidder's shell on the eighth shell, at r = |x_c|", "[app]") {
  json j = read_deck_json("spherical/kidder_shell_10");
  j["mesh"]["layout"]["cells"] = 2;
  const Deck deck = parse_deck(j.dump());
  const HydroState s = hydro::app::initial_state(deck);
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  REQUIRE(s.mesh.num_cells() == 96);
  for (Index c = 0; c < 96; ++c) {
    INFO("cell " << c);
    const auto nodes = s.mesh.cell_nodes_of(c);
    Vec3 x = {0.0, 0.0, 0.0};
    for (const Index p : nodes) {
      x[0] += s.mesh.node_x[p] / nodes.size();
      x[1] += s.mesh.node_y[p] / nodes.size();
      x[2] += s.mesh.node_z[p] / nodes.size();
    }
    const double g = 5.0 / 3.0;
    const double rho = hydro::app::kidder_density(*deck.kidder, g, std::hypot(x[0], x[1], x[2]));
    CHECK_THAT(s.mass[c] / hydro::lagrangian::cell_volume(s.mesh, c, faces),
               WithinRel(rho, 1e-13));
    CHECK(s.vel_x[c] == 0.0);
    CHECK(s.vel_y[c] == 0.0);
    CHECK(s.vel_z[c] == 0.0);
    CHECK_THAT(s.total_energy[c], WithinRel(std::pow(rho, g - 1.0) / (g - 1.0), 1e-13));
  }
}

namespace {

// A profile file in the format of tests/oracle_data/guderley.json, written
// to the temporary directory: at t = 0, rho = 1 + r, u = -r, P = 2 r on
// r in {0, 1, 2, 3}, a jump at 1.5 (between two samples) and one at 2 (on
// a sample); a second profile at t = 0.5 the deck must not take.
std::string write_profile_file(const std::string& name, const json& profile_t0) {
  const json table = {
      {"gamma", 1.4},
      {"profiles",
       {{{"t", 0.5}, {"x", {0, 3}}, {"density", {9, 9}}, {"velocity", {9, 9}},
         {"pressure", {9, 9}}},
        profile_t0}}};
  const auto path = std::filesystem::temp_directory_path() / name;
  std::ofstream out(path);
  out << table.dump();
  return path.string();
}

json linear_profile() {
  return {{"t", 0.0},
          {"x", {0, 1, 2, 3}},
          {"density", {1, 2, 3, 4}},
          {"velocity", {0, -1, -2, -3}},
          {"pressure", {0, 2, 4, 6}},
          {"jumps", {1.5, 2.0}}};
}

// A 4 x 3 quarter disc r in [0, 2] (polar, the axis cells triangular),
// walls on the planes, outflow at r = 2, the profile above.
json profile_deck(const std::string& profile_path) {
  json j = json::parse(R"({
    "mesh": {"cells": [4, 3, 1], "min": [0, 0, 0], "max": [2, 90, 0.1], "mapping": "polar"},
    "eos": {"type": "ideal_gas", "gamma": 1.4},
    "boundaries": {"x_min": "outflow", "x_max": "outflow", "y_min": "symmetry",
                   "y_max": "symmetry", "z_min": "symmetry", "z_max": "symmetry"},
    "time": {"t_end": 0.01}
  })");
  j["initial"] = {{"radial_profile", profile_path}};
  return j;
}

}  // namespace

TEST_CASE("parse_deck: the radial profile from a table", "[io]") {
  const std::string file = write_profile_file("hydro_test_profile.json", linear_profile());
  const Deck d = parse_deck(profile_deck(file).dump());
  REQUIRE(d.radial_profile);
  // The t = 0 profile, not the other one.
  CHECK(d.radial_profile->r == std::vector<double>{0, 1, 2, 3});
  CHECK(d.radial_profile->density == std::vector<double>{1, 2, 3, 4});
  CHECK(d.radial_profile->velocity == std::vector<double>{0, -1, -2, -3});
  CHECK(d.radial_profile->pressure == std::vector<double>{0, 2, 4, 6});
  CHECK(d.radial_profile->jumps == std::vector<double>{1.5, 2.0});
  CHECK(!d.kidder);
  CHECK(!parse_deck(small_deck().dump()).radial_profile);

  // A relative path is relative to base_dir (read_deck: the deck's
  // directory), else to the current directory.
  const std::string dir = std::filesystem::temp_directory_path().string();
  const Deck rel = parse_deck(profile_deck("hydro_test_profile.json").dump(), dir);
  REQUIRE(rel.radial_profile);
  CHECK(rel.radial_profile->density == d.radial_profile->density);
  {
    const auto deck_path = std::filesystem::temp_directory_path() / "hydro_test_profile_deck.json";
    std::ofstream out(deck_path);
    out << profile_deck("hydro_test_profile.json").dump();
    out.close();
    CHECK(hydro::io::read_deck(deck_path.string()).radial_profile->r.size() == 4);
    std::filesystem::remove(deck_path);
  }

  json j = profile_deck(file);
  j["initial"]["background"] = {{"density", 1}, {"pressure", 1}};
  check_rejected(j, "initial.radial_profile: excludes background, regions, energy_spike, "
                    "taylor_green and kidder");
  j = profile_deck("/nonexistent/profile.json");
  check_rejected(j, "initial.radial_profile: cannot open /nonexistent/profile.json");
  j = profile_deck(file);
  j["eos"]["gamma"] = 5.0 / 3.0;
  check_rejected(j, ".gamma: differs from eos.gamma");
  j["initial"]["radial_profile"] = 1.0;
  check_rejected(j, "initial.radial_profile: expected a string");

  // Malformed tables.
  auto rejected_table = [&](json profile, const std::string& message) {
    const std::string bad = write_profile_file("hydro_test_bad_profile.json", profile);
    check_rejected(profile_deck(bad), message);
    std::filesystem::remove(bad);
  };
  json p = linear_profile();
  p["t"] = 0.1;
  rejected_table(p, "has no profile at t = 0");
  p = linear_profile();
  p["density"] = {1, 2, 3};
  rejected_table(p, ".density: expected an array as long as \"x\"");
  p = linear_profile();
  p["x"] = {0, 1, 1, 3};
  rejected_table(p, ".x: must be increasing");
  p = linear_profile();
  p["density"][0] = 0.0;
  rejected_table(p, ".density: must be > 0");
  p = linear_profile();
  p["pressure"][1] = -1.0;
  rejected_table(p, ".pressure: must be >= 0");
  p = linear_profile();
  p.erase("velocity");
  rejected_table(p, ".velocity: missing");
  std::filesystem::remove(file);
}

TEST_CASE("radial_profile_at: linear between samples, one-sided at jumps", "[io]") {
  hydro::io::RadialProfile p;
  p.path = "test";
  p.r = {0, 1, 2, 3};
  p.density = {1, 2, 3, 4};
  p.velocity = {0, -1, -2, -3};
  p.pressure = {0, 2, 4, 6};
  using hydro::io::radial_profile_at;
  using V = std::array<double, 3>;
  CHECK(radial_profile_at(p, 0.0) == V{1, 0, 0});
  CHECK(radial_profile_at(p, 0.25) == V{1.25, -0.25, 0.5});
  CHECK(radial_profile_at(p, 3.0) == V{4, -3, 6});
  CHECK(radial_profile_at(p, 1.5) == V{2.5, -1.5, 3});
  // A jump between samples: each side takes its own sample; at the jump,
  // the outer one. A jump on a sample: the interval below it is one-sided.
  p.jumps = {1.5, 2.0};
  CHECK(radial_profile_at(p, 1.25) == V{2, -1, 2});
  CHECK(radial_profile_at(p, 1.5) == V{3, -2, 4});
  CHECK(radial_profile_at(p, 1.75) == V{3, -2, 4});
  CHECK(radial_profile_at(p, 1.0) == V{2, -1, 2});
  CHECK(radial_profile_at(p, 2.0) == V{3, -2, 4});
  CHECK(radial_profile_at(p, 2.5) == V{3.5, -2.5, 5});
  CHECK_THROWS_WITH(radial_profile_at(p, 3.5),
                    ContainsSubstring("radial profile test: r = 3.5 is outside its samples"));
  CHECK_THROWS_AS(radial_profile_at(p, -0.1), std::runtime_error);
}

TEST_CASE("initial_state: the radial profile at the cell centroids", "[app]") {
  const std::string file = write_profile_file("hydro_test_profile_state.json", linear_profile());
  const Deck deck = parse_deck(profile_deck(file).dump());
  std::filesystem::remove(file);
  const HydroState s = hydro::app::initial_state(deck);
  const auto centers = hydro::lagrangian::cell_centers(s.mesh);
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  REQUIRE(s.mesh.num_cells() == 12);
  for (Index c = 0; c < 12; ++c) {
    INFO("cell " << c);
    const double x = centers[c][0], y = centers[c][1], r = std::hypot(x, y);
    // Rings at r in [0, 0.5], ..., [1.5, 2]: centroids below 2, none on a
    // jump. Up to 1 linear (rho = 1 + r); (1, 2] has the jump at 1.5, so
    // one-sided: the sample at 1 below it, the one at 2 above.
    const double rho = r <= 1.0 ? 1.0 + r : (r < 1.5 ? 2.0 : 3.0);
    const double u = r <= 1.0 ? -r : (r < 1.5 ? -1.0 : -2.0);
    CHECK_THAT(s.mass[c] / hydro::lagrangian::cell_volume(s.mesh, c, faces),
               WithinRel(rho, 1e-14));
    // Radial: V = u (x, y) / r.
    CHECK_THAT(s.vel_x[c], WithinAbs(u * x / r, 1e-15));
    CHECK_THAT(s.vel_y[c], WithinAbs(u * y / r, 1e-15));
    CHECK(s.vel_z[c] == 0.0);
    // P = 2 r likewise: eps = P / (0.4 rho), plus u^2 / 2.
    const double p = r <= 1.0 ? 2.0 * r : (r < 1.5 ? 2.0 : 4.0);
    CHECK_THAT(s.total_energy[c], WithinRel(p / (0.4 * rho) + 0.5 * u * u, 1e-14));
  }
}

TEST_CASE("parse_deck: intermediate dumps", "[io]") {
  CHECK(parse_deck(small_deck().dump()).dumps.empty());
  json j = small_deck();
  j["output"] = {{"dumps", {{{"t", 0.05}, {"path", "a.json"}}, {{"t", 0.1}, {"path", "b.json"}}}}};
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.dumps.size() == 2);
  CHECK(d.dumps[0].t == 0.05);
  CHECK(d.dumps[0].path == "a.json");
  CHECK(d.dumps[1].t == 0.1);
  CHECK(d.dumps[1].path == "b.json");

  j["output"]["dumps"] = {{{"t", 0.2}, {"path", "a.json"}}};
  check_rejected(j, "output.dumps[0].t: must be inside (0, time.t_end)");
  j["output"]["dumps"] = {{{"t", 0.0}, {"path", "a.json"}}};
  check_rejected(j, "output.dumps[0].t: must be inside (0, time.t_end)");
  j["output"]["dumps"] = {{{"t", 0.1}, {"path", "a.json"}}, {{"t", 0.1}, {"path", "b.json"}}};
  check_rejected(j, "output.dumps[1].t: must exceed the previous dump's t");
  j["output"]["dumps"] = {{{"t", 0.1}}};
  check_rejected(j, "output.dumps[0].path: missing");
  j["output"]["dumps"] = {{{"t", 0.1}, {"path", "a.json"}, {"format", "x"}}};
  check_rejected(j, "output.dumps[0].format: unknown key");
  j["output"]["dumps"] = {{"t", 0.1}};
  check_rejected(j, "output.dumps: expected an array");
}

TEST_CASE("run: an intermediate dump is the state of a run to its time", "[app]") {
  // The step before a dump is cut to land on it, as the last step on t_end,
  // so the dump at 0.07 is bit for bit the final state of the same deck run
  // to t_end = 0.07, at both orders; the run then goes on to t_end.
  const auto dir = std::filesystem::temp_directory_path();
  const std::string path = (dir / "hydro_test_intermediate_dump.json").string();
  for (const int order : {1, 2}) {
    INFO("order " << order);
    json j = small_deck();
    j["scheme"] = {{"order", order}};
    j["output"] = {{"dumps", {{{"t", 0.07}, {"path", path}}}}, {"log_every", 0}};
    std::filesystem::remove(path);
    std::ostringstream log;
    const auto full = hydro::app::run(parse_deck(j.dump()), log);
    CHECK(full.t == 0.2);
    CHECK_THAT(log.str(), ContainsSubstring("wrote " + path + " at t = 0.07"));

    json short_deck = small_deck();
    short_deck["scheme"] = {{"order", order}};
    short_deck["time"]["t_end"] = 0.07;
    std::ostringstream quiet;
    const auto to_dump = hydro::app::run(parse_deck(short_deck.dump()), quiet);

    std::ifstream in(path);
    REQUIRE(in);
    const json dump = json::parse(in);
    CHECK(dump["t"].get<double>() == 0.07);
    CHECK(dump["steps"].get<long>() == to_dump.steps);
    CHECK(dump["steps"].get<long>() < full.steps);
    CHECK(dump["cells"]["velocity_x"].get<std::vector<double>>() == to_dump.state.vel_x);
    CHECK(dump["nodes"]["x"].get<std::vector<double>>() == to_dump.state.mesh.node_x);
    CHECK(dump["cells"]["mass"].get<std::vector<double>>() == to_dump.state.mass);
  }
  std::filesystem::remove(path);
}

namespace {

// A 4x4x1 quarter plane [0, 1]^2 x [0, 0.25], walls everywhere, cold gas
// at rest with an energy spike at the origin (a small Sedov deck).
json spike_deck() {
  return json::parse(R"({
    "mesh": {"cells": [4, 4, 1], "min": [0, 0, 0], "max": [1, 1, 0.25]},
    "eos": {"type": "ideal_gas", "gamma": 1.4},
    "boundaries": {"x_min": "symmetry", "x_max": "symmetry", "y_min": "symmetry",
                   "y_max": "symmetry", "z_min": "symmetry", "z_max": "symmetry"},
    "initial": {
      "background": {"density": 2, "pressure": 1e-6},
      "energy_spike": {"at": [0, 0, 0], "energy_per_length": 0.5}
    },
    "time": {"t_end": 0.1}
  })");
}

}  // namespace

TEST_CASE("parse_deck: the energy spike", "[io]") {
  CHECK(!parse_deck(small_deck().dump()).energy_spike);
  json j = spike_deck();
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.energy_spike);
  CHECK(d.energy_spike->at == hydro::io::Vec3{0.0, 0.0, 0.0});
  CHECK(d.energy_spike->energy_per_length == 0.5);
  CHECK(d.background.density == 2.0);

  j["initial"]["energy_spike"]["energy_per_length"] = 0.0;
  check_rejected(j, "initial.energy_spike.energy_per_length: must be > 0");
  j = spike_deck();
  j["initial"]["energy_spike"].erase("at");
  check_rejected(j, "initial.energy_spike.at: missing");
  j = spike_deck();
  j["initial"]["energy_spike"]["energy"] = 1.0;
  check_rejected(j, "initial.energy_spike: expected exactly one of \"energy_per_length\" and "
                    "\"energy\"");
  j["initial"]["energy_spike"].erase("energy_per_length");
  const Deck p = parse_deck(j.dump());
  REQUIRE(p.energy_spike);
  CHECK(p.energy_spike->energy == 1.0);
  CHECK(p.energy_spike->energy_per_length == 0.0);
  j["initial"]["energy_spike"]["energy"] = -1.0;
  check_rejected(j, "initial.energy_spike.energy: must be > 0");
  j["initial"]["energy_spike"].erase("energy");
  check_rejected(j, "initial.energy_spike: expected exactly one of \"energy_per_length\" and "
                    "\"energy\"");
  j = spike_deck();
  j["initial"]["energy_spike"]["color"] = 1.0;
  check_rejected(j, "initial.energy_spike.color: unknown key");
  j = spike_deck();
  j["initial"]["energy_spike"]["at"] = {0, 0};
  check_rejected(j, "initial.energy_spike.at: expected an array of 3 numbers");
  j = spike_deck();
  j["initial"] = {{"taylor_green", json::object()},
                  {"energy_spike", spike_deck()["initial"]["energy_spike"]}};
  check_rejected(j, "initial.taylor_green: excludes background, regions and energy_spike");
}

TEST_CASE("initial_state: the energy spike goes into the cells on its line", "[app]") {
  using hydro::eos::IdealGasEOS;
  const double cell_mass = 2.0 * 0.25 * 0.25 * 0.25;  // rho = 2, cubic cells of 0.25
  const double eps_background = 1e-6 / (0.4 * 2.0);
  auto total = [](const HydroState& s) {
    double e = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) e += s.mass[c] * s.total_energy[c];
    return e;
  };

  // At the origin: only the corner cell 0, which holds E L_z = 0.5 x 0.25
  // as internal energy (its background eps replaced), the rest untouched.
  const HydroState s = hydro::app::initial_state(parse_deck(spike_deck().dump()));
  REQUIRE(s.mesh.num_cells() == 16);
  CHECK_THAT(s.mass[0] * s.total_energy[0], WithinRel(0.125, 1e-14));
  for (Index c = 1; c < 16; ++c) {
    INFO("cell " << c);
    CHECK_THAT(s.total_energy[c], WithinRel(eps_background, 1e-14));
  }
  CHECK_THAT(total(s), WithinRel(0.125 + 15 * cell_mass * eps_background, 1e-14));
  const auto thermo = hydro::lagrangian::cell_thermo(
      s, hydro::lagrangian::cell_face_vectors(s.mesh), IdealGasEOS(1.4));
  CHECK_THAT(thermo.pressure[0], WithinRel(0.4 * 0.125 / (0.25 * 0.25 * 0.25), 1e-13));

  // At an interior node: the four cells around it, split by mass (one eps),
  // on a thicker slab (E is per unit length: L_z = 0.5 doubles it). Cells
  // 5, 6, 9, 10 share the node (0.5, 0.5, 0).
  json j = spike_deck();
  j["mesh"]["max"] = {1, 1, 0.5};
  j["initial"]["energy_spike"]["at"] = {0.5, 0.5, 0};
  const HydroState t = hydro::app::initial_state(parse_deck(j.dump()));
  for (Index c = 0; c < 16; ++c) {
    INFO("cell " << c);
    const bool spiked = c == 5 || c == 6 || c == 9 || c == 10;
    const double eps = spiked ? 0.5 * 0.5 / (4 * 2.0 * cell_mass) : eps_background;
    CHECK_THAT(t.total_energy[c], WithinRel(eps, 1e-14));
  }

  // A line source along z: on a forest whose corner tree is refined once
  // (two z layers there), its two children on the z axis, one per layer,
  // alike, whatever at[2].
  j = spike_deck();
  j["mesh"]["producer"] = "forest";
  j["mesh"]["refine"] = {{{"min", {0, 0, 0}}, {"max", {0.25, 0.25, 0.25}}, {"level", 1}}};
  j["initial"]["energy_spike"]["at"] = {0, 0, 0.2};
  const HydroState u = hydro::app::initial_state(parse_deck(j.dump()));
  const double child_mass = cell_mass / 8.0;
  int on_axis = 0;
  for (Index c = 0; c < u.mesh.num_cells(); ++c) {
    INFO("cell " << c);
    const auto nodes = u.mesh.cell_nodes_of(c);
    const bool axis = std::any_of(nodes.begin(), nodes.end(), [&](Index p) {
      return u.mesh.node_x[p] == 0.0 && u.mesh.node_y[p] == 0.0;
    });
    on_axis += axis;
    if (axis) CHECK_THAT(u.total_energy[c], WithinRel(0.125 / (2 * child_mass), 1e-14));
  }
  CHECK(on_axis == 2);
  CHECK_THAT(total(u), WithinRel(0.125 + 15 * cell_mass * eps_background +
                                     6 * child_mass * eps_background, 1e-12));

  // On a line no node is on.
  j = spike_deck();
  j["initial"]["energy_spike"]["at"] = {0.1, 0, 0};
  CHECK_THROWS_WITH(hydro::app::initial_state(parse_deck(j.dump())),
                    ContainsSubstring("no cell has a node on the energy spike's line"));
}

TEST_CASE("initial_state: a point energy spike goes into the cells with a node at it", "[app]") {
  // The cube [0, 1]^3 in 4^3 cells of 0.25 (the forest, as the cube Sedov
  // decks), rho = 2, a total energy of 0.5 at a point.
  const double cell_mass = 2.0 * 0.25 * 0.25 * 0.25;
  const double eps_background = 1e-6 / (0.4 * 2.0);
  json j = spike_deck();
  j["mesh"]["cells"] = {4, 4, 4};
  j["mesh"]["max"] = {1, 1, 1};
  j["mesh"]["producer"] = "forest";
  j["initial"]["energy_spike"] = {{"at", {0, 0, 0}}, {"energy", 0.5}};
  auto spiked = [](const HydroState& s, Index c, const hydro::io::Vec3& at) {
    const auto nodes = s.mesh.cell_nodes_of(c);
    return std::any_of(nodes.begin(), nodes.end(), [&](Index p) {
      return s.mesh.node_x[p] == at[0] && s.mesh.node_y[p] == at[1] && s.mesh.node_z[p] == at[2];
    });
  };
  auto total = [](const HydroState& s) {
    double e = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) e += s.mass[c] * s.total_energy[c];
    return e;
  };

  // At the origin, the corner cell alone holds it; at an interior node, the
  // 8 cells around it, split by mass.
  for (const auto& at : {hydro::io::Vec3{0, 0, 0}, hydro::io::Vec3{0.5, 0.5, 0.5}}) {
    j["initial"]["energy_spike"]["at"] = {at[0], at[1], at[2]};
    const HydroState s = hydro::app::initial_state(parse_deck(j.dump()));
    REQUIRE(s.mesh.num_cells() == 64);
    const int around = at[0] == 0.0 ? 1 : 8;
    int count = 0;
    for (Index c = 0; c < 64; ++c) {
      INFO("cell " << c);
      const bool in = spiked(s, c, at);
      count += in;
      CHECK_THAT(s.total_energy[c],
                 WithinRel(in ? 0.5 / (around * cell_mass) : eps_background, 1e-14));
    }
    CHECK(count == around);
    CHECK_THAT(total(s), WithinRel(0.5 + (64 - around) * cell_mass * eps_background, 1e-14));
  }

  // A point on the line through a node but not at a node: none (a line
  // source would take the four cells around x = y = 0.5).
  j["initial"]["energy_spike"]["at"] = {0.5, 0.5, 0.1};
  CHECK_THROWS_WITH(hydro::app::initial_state(parse_deck(j.dump())),
                    ContainsSubstring("no cell has a node at the energy spike's point"));
}

namespace {

// The eighth shell r in [0.9, 1] at n = 2, at rest, a pressure on each sphere.
json shell_deck() {
  return json::parse(R"({
    "mesh": {"layout": {"type": "eighth_shell", "r_inner": 0.9, "r_outer": 1.0, "cells": 2}},
    "eos": {"type": "ideal_gas", "gamma": 1.4},
    "boundaries": {"x_min": "symmetry", "y_min": "symmetry", "z_min": "symmetry",
                   "outer": {"type": "pressure", "value": 2.0},
                   "inner": {"type": "pressure", "value": 1.0}},
    "initial": {"background": {"density": 1.0, "pressure": 1.0}},
    "time": {"t_end": 0.01}
  })");
}

// For each cell of m, its images under the five permutations of (x, y, z)
// other than the identity: the cell whose centroid (the mean of its nodes)
// is the permuted centroid, matched to tol; -1 where there is none.
std::vector<std::array<Index, 5>> permutation_images(const hydro::mesh::Mesh& m, double tol) {
  std::map<std::array<long long, 3>, Index> at;
  std::vector<Vec3> centroid(static_cast<std::size_t>(m.num_cells()));
  for (Index c = 0; c < m.num_cells(); ++c) {
    const auto nodes = m.cell_nodes_of(c);
    Vec3 x = {0.0, 0.0, 0.0};
    for (const Index p : nodes) {
      x[0] += m.node_x[p] / nodes.size();
      x[1] += m.node_y[p] / nodes.size();
      x[2] += m.node_z[p] / nodes.size();
    }
    centroid[c] = x;
    at[{std::llround(x[0] / tol), std::llround(x[1] / tol), std::llround(x[2] / tol)}] = c;
  }
  constexpr std::array<std::array<int, 3>, 5> kPerms = {
      {{1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}}};
  std::vector<std::array<Index, 5>> images(centroid.size());
  for (std::size_t c = 0; c < centroid.size(); ++c) {
    for (std::size_t k = 0; k < kPerms.size(); ++k) {
      const Vec3& x = centroid[c];
      const auto& q = kPerms[k];
      const auto it = at.find({std::llround(x[q[0]] / tol), std::llround(x[q[1]] / tol),
                               std::llround(x[q[2]] / tol)});
      images[c][k] = it == at.end() ? -1 : it->second;
    }
  }
  return images;
}

}  // namespace

TEST_CASE("parse_deck: mesh.layout, the eighth sphere and the eighth shell", "[io]") {
  // decks/spherical/sedov_eighth_20.json: the planes' walls, outflow on the
  // sphere, in the layout's slots of the boundary set.
  const Deck d = parse_deck(read_deck_json("spherical/sedov_eighth_20").dump());
  REQUIRE(d.layout);
  CHECK(d.layout->type == hydro::io::LayoutType::EighthSphere);
  CHECK(d.layout->radius == 1.2);
  CHECK(d.layout->r_inner == 0.0);
  CHECK(d.layout->cells == 20);
  CHECK(d.producer == hydro::io::MeshProducer::Forest);
  CHECK(d.boundaries[hydro::io::kLayoutPlaneX].type == BoundaryType::Symmetry);
  CHECK(d.boundaries[hydro::io::kLayoutPlaneY].type == BoundaryType::Symmetry);
  CHECK(d.boundaries[hydro::io::kLayoutPlaneZ].type == BoundaryType::Symmetry);
  CHECK(d.boundaries[hydro::io::kLayoutOuter].type == BoundaryType::Outflow);
  REQUIRE(d.energy_spike);
  CHECK(d.energy_spike->energy == 0.106384);
  CHECK(d.warnings.empty());

  const Deck s = parse_deck(shell_deck().dump());
  REQUIRE(s.layout);
  CHECK(s.layout->type == hydro::io::LayoutType::EighthShell);
  CHECK(s.layout->r_inner == 0.9);
  CHECK(s.layout->radius == 1.0);
  CHECK(s.layout->cells == 2);
  CHECK(s.boundaries[hydro::io::kLayoutOuter].type == BoundaryType::Pressure);
  CHECK(s.boundaries[hydro::io::kLayoutOuter].pressure == 2.0);
  CHECK(s.boundaries[hydro::io::kLayoutInner].type == BoundaryType::Pressure);
  CHECK(s.boundaries[hydro::io::kLayoutInner].pressure == 1.0);
  for (const int cells : {1, 3, 40}) {
    json j = shell_deck();
    j["mesh"]["layout"]["cells"] = cells;
    CHECK(parse_deck(j.dump()).layout->cells == cells);
  }
  for (const int cells : {40, 80, 160}) {
    json j = read_deck_json("spherical/sedov_eighth_20");
    j["mesh"]["layout"]["cells"] = cells;
    CHECK(parse_deck(j.dump()).layout->cells == cells);
  }
}

TEST_CASE("parse_deck: rejects bad layouts, naming the key", "[io]") {
  const json sphere = read_deck_json("spherical/sedov_eighth_20");
  json j = sphere;
  j["mesh"]["cells"] = {4, 4, 4};
  check_rejected(j, "mesh.cells: not with mesh.layout");
  j = sphere;
  j["mesh"]["producer"] = "forest";
  check_rejected(j, "mesh.producer: not with mesh.layout");
  j = sphere;
  j["mesh"]["layout"]["type"] = "eighth_cube";
  check_rejected(j, "mesh.layout.type: expected \"eighth_sphere\" or \"eighth_shell\"");
  for (const int cells : {0, 10, 30, 60}) {
    j = sphere;
    j["mesh"]["layout"]["cells"] = cells;
    check_rejected(j, "mesh.layout.cells: must be 20 2^k");
  }
  j = sphere;
  j["mesh"]["layout"]["cells"] = 1L << 40;
  check_rejected(j, "mesh.layout.cells: too large");
  j = sphere;
  j["mesh"]["layout"]["radius"] = 0.0;
  check_rejected(j, "mesh.layout.radius: must be > 0");
  j = sphere;
  j["mesh"]["layout"]["r_inner"] = 0.5;
  check_rejected(j, "mesh.layout.r_inner: unknown key");
  j = shell_deck();
  j["mesh"]["layout"]["radius"] = 1.0;
  check_rejected(j, "mesh.layout.radius: unknown key");
  j = shell_deck();
  j["mesh"]["layout"]["r_outer"] = 0.9;
  check_rejected(j, "mesh.layout.r_outer: must exceed r_inner");
  j = shell_deck();
  j["mesh"]["layout"]["r_inner"] = 0.0;
  check_rejected(j, "mesh.layout.r_inner: must be > 0");
  j = shell_deck();
  j["mesh"]["layout"]["cells"] = 0;
  check_rejected(j, "mesh.layout.cells: must be >= 1");
  j = shell_deck();
  j["mesh"]["layout"].erase("cells");
  check_rejected(j, "mesh.layout.cells: missing");
  // The sides are the layout's: a box's x_max is not one, nor the eighth
  // sphere's inner; each of its own is required.
  j = sphere;
  j["boundaries"]["x_max"] = "symmetry";
  check_rejected(j, "boundaries.x_max: not a side of mesh.layout (its sides: x_min, y_min, "
                    "z_min, outer)");
  j = sphere;
  j["boundaries"]["inner"] = "symmetry";
  check_rejected(j, "boundaries.inner: not a side of mesh.layout");
  j = sphere;
  j["boundaries"].erase("outer");
  check_rejected(j, "boundaries.outer: missing");
  j = shell_deck();
  j["boundaries"].erase("inner");
  check_rejected(j, "boundaries.inner: missing");
  // No slab for a line source; AMR is not on a layout, Kidder's shell not on
  // the eighth sphere.
  j = sphere;
  j["initial"]["energy_spike"] = {{"at", {0, 0, 0}}, {"energy_per_length", 1.0}};
  check_rejected(j, "initial.energy_spike.energy_per_length: a line source needs a box");
  j = sphere;
  j["amr"] = {{"criterion", {{"type", "ao2"}, {"threshold", 0.02}, {"max_level", 2}}}};
  check_rejected(j, "amr: not on mesh.layout");
  j = sphere;
  j["initial"] = {{"kidder", json::object()}};
  check_rejected(j, "initial.kidder: needs a shell: mesh.layout \"eighth_shell\"");
}

TEST_CASE("initial_mesh: a layout deck's mesh is its forest's", "[app]") {
  // The layout's forest (forest::make_forest), its mesh placed by the
  // blocks' mappings, bit for bit; its boundary faces tagged in the deck's
  // slots.
  const auto same = [](const hydro::mesh::Mesh& a, const hydro::mesh::Mesh& b) {
    CHECK(a.num_cells() == b.num_cells());
    CHECK(a.node_x == b.node_x);
    CHECK(a.node_y == b.node_y);
    CHECK(a.node_z == b.node_z);
    CHECK(a.cell_nodes == b.cell_nodes);
    CHECK(a.face_boundary == b.face_boundary);
  };
  const hydro::mesh::Mesh sphere =
      hydro::app::initial_mesh(parse_deck(read_deck_json("spherical/sedov_eighth_20").dump()));
  CHECK(sphere.num_cells() == 1948);
  same(sphere, hydro::forest::make_forest(hydro::forest::eighth_sphere(1.2, 20)).mesh().mesh);
  const hydro::mesh::Mesh shell = hydro::app::initial_mesh(parse_deck(shell_deck().dump()));
  CHECK(shell.num_cells() == 96);
  same(shell, hydro::forest::make_forest(hydro::forest::eighth_shell(0.9, 1.0, 2)).mesh().mesh);
  std::array<Index, hydro::mesh::kNumSides> per_slot{};
  for (const int tag : shell.face_boundary) {
    if (tag != hydro::mesh::kInteriorFace) ++per_slot[static_cast<std::size_t>(tag)];
  }
  // Each plane two sectors' n x 2n sides, each sphere 3 (2n)^2 faces.
  CHECK(per_slot == std::array<Index, 6>{16, 48, 16, 48, 16, 0});
}

TEST_CASE("initial_state: the eighth sphere's energy spike goes into the origin's cell", "[app]") {
  // The cube block's cell at the origin, the only one with a node there, at
  // every resolution (the cube at level k).
  for (const int cells : {20, 40}) {
    INFO(cells << " cells along a radius");
    json j = read_deck_json("spherical/sedov_eighth_20");
    j["mesh"]["layout"]["cells"] = cells;
    const HydroState s = hydro::app::initial_state(parse_deck(j.dump()));
    const double eps_background = 1e-6 / 0.4;
    const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
    int spiked = 0;
    double energy = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      const auto nodes = s.mesh.cell_nodes_of(c);
      const bool at_origin = std::any_of(nodes.begin(), nodes.end(), [&](Index p) {
        return s.mesh.node_x[p] == 0.0 && s.mesh.node_y[p] == 0.0 && s.mesh.node_z[p] == 0.0;
      });
      spiked += at_origin;
      if (at_origin) {
        // A cube of a = 1.2 / 20 / 2^k.
        const double a = 1.2 / cells;
        CHECK_THAT(hydro::lagrangian::cell_volume(s.mesh, c, faces), WithinRel(a * a * a, 1e-14));
        CHECK_THAT(s.total_energy[c], WithinRel(0.106384 / s.mass[c], 1e-14));
      } else {
        CHECK_THAT(s.total_energy[c], WithinRel(eps_background, 1e-14));
      }
      energy += s.mass[c] * s.total_energy[c];
    }
    CHECK(spiked == 1);
    CHECK_THAT(energy, WithinRel(0.106384, 1e-4));
  }
}

TEST_CASE("hydro_run: Sedov on the eighth sphere, 20 x 64, symmetric and conservative",
          "[app][integration]") {
  // decks/spherical/sedov_eighth_20.json to t = 1 at order 1 (363 steps),
  // and at order 2 to t = 0.1: the mesh maps onto itself under the six
  // permutations of (x, y, z), so the state does (each cell's density that
  // of its images, by centroid at t = 0); the shock is short of the sphere,
  // so the outflow side's pressure is the background's, the gas at rest
  // there, and mass and total energy are conserved. Measured: permutation
  // error 9.4e-15 at order 1 and 5.1e-15 at order 2, total energy within
  // 8e-15; the densest cell at r = 0.974 at t = 1 and 0.378 at t = 0.1,
  // the exact shock at 1 and 0.398 (Task 50 measures and gates the family).
  const json deck = read_deck_json("spherical/sedov_eighth_20");
  const auto images = permutation_images(hydro::app::initial_mesh(parse_deck(deck.dump())),
                                         1e-9);
  for (const int order : {1, 2}) {
    INFO("order " << order);
    json j = deck;
    j["scheme"] = {{"order", order}};
    if (order == 2) j["time"]["t_end"] = 0.1;
    j["output"] = {{"log_every", 0}};
    const Deck d = parse_deck(j.dump());
    const HydroState start = hydro::app::initial_state(d);
    std::ostringstream log;
    const auto r = hydro::app::run(d, log);
    CHECK(r.t == d.t_end);
    if (order == 1) CHECK(r.steps == 363);
    double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
    for (Index c = 0; c < start.mesh.num_cells(); ++c) {
      m0 += start.mass[c];
      e0 += start.mass[c] * start.total_energy[c];
      m1 += r.state.mass[c];
      e1 += r.state.mass[c] * r.state.total_energy[c];
    }
    CHECK_THAT(m1, WithinRel(m0, 1e-14));
    CHECK_THAT(e1, WithinRel(e0, 1e-13));
    const auto faces = hydro::lagrangian::cell_face_vectors(r.state.mesh);
    double worst = 0.0;
    Index missing = 0, densest = 0;
    std::vector<double> rho(images.size());
    for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
      rho[c] = r.state.mass[c] / hydro::lagrangian::cell_volume(r.state.mesh, c, faces);
      if (rho[c] > rho[densest]) densest = c;
    }
    for (std::size_t c = 0; c < images.size(); ++c) {
      for (const Index i : images[c]) {
        if (i < 0) {
          ++missing;
        } else {
          worst = std::max(worst, std::abs(rho[c] - rho[i]) / std::min(rho[c], rho[i]));
        }
      }
    }
    CHECK(missing == 0);
    CHECK(worst < 1e-12);
    const auto nodes = r.state.mesh.cell_nodes_of(densest);
    Vec3 x = {0.0, 0.0, 0.0};
    for (const Index q : nodes) {
      x[0] += r.state.mesh.node_x[q] / nodes.size();
      x[1] += r.state.mesh.node_y[q] / nodes.size();
      x[2] += r.state.mesh.node_z[q] / nodes.size();
    }
    // The exact shock at r = t^(2/5) (decisions.md, "v0.5 setups").
    CHECK_THAT(std::hypot(x[0], x[1], x[2]), WithinAbs(std::pow(d.t_end, 0.4), 0.05));
  }
}

namespace {

struct ShellNumbers {
  int order;
  double l1, inner, outer, entropy;
};

void check_kidder_shell(const ShellNumbers& want) {
  // decks/spherical/kidder_shell_10.json (v0.5 gate item 2, thesis Sec. 3.6)
  // at one order: the L1 density error at r = |x_c|, the entropy error and
  // the spheres' mean radii as scripts/kidder_shell.py measures them, mass
  // conserved, the state its images' under the permutations of (x, y, z).
  // The gate itself is the script's, at 10, 20 and 40.
  const json base = read_deck_json("spherical/kidder_shell_10");
  const hydro::mesh::Mesh initial = hydro::app::initial_mesh(parse_deck(base.dump()));
  const auto images = permutation_images(initial, 1e-9);
  INFO("order " << want.order);
  json j = base;
  j["scheme"] = {{"order", want.order}};
  j["output"] = {{"log_every", 0}};
  const Deck d = parse_deck(j.dump());
  double m0 = 0.0, m1 = 0.0;
  for (const double m : hydro::app::initial_state(d).mass) m0 += m;
  std::ostringstream log;
  const auto r = hydro::app::run(d, log);
  CHECK(r.t == d.t_end);
  const auto& mesh = r.state.mesh;
  const auto faces = hydro::lagrangian::cell_face_vectors(mesh);
  std::vector<double> rho(images.size());
  double entropy = 0.0, error = 0.0;
  for (Index c = 0; c < mesh.num_cells(); ++c) {
    const double volume = hydro::lagrangian::cell_volume(mesh, c, faces);
    rho[c] = r.state.mass[c] / volume;
    m1 += r.state.mass[c];
    const double kinetic = 0.5 * (r.state.vel_x[c] * r.state.vel_x[c] +
                                  r.state.vel_y[c] * r.state.vel_y[c] +
                                  r.state.vel_z[c] * r.state.vel_z[c]);
    const double p = (d.gamma - 1.0) * rho[c] * (r.state.total_energy[c] - kinetic);
    entropy = std::max(entropy, std::abs(p / std::pow(rho[c], d.gamma) - 1.0));
    const auto nodes = mesh.cell_nodes_of(c);
    Vec3 x = {0.0, 0.0, 0.0};
    for (const Index q : nodes) {
      x[0] += mesh.node_x[q] / nodes.size();
      x[1] += mesh.node_y[q] / nodes.size();
      x[2] += mesh.node_z[q] / nodes.size();
    }
    error += volume * std::abs(rho[c] - hydro::app::kidder_exact_density(
                                            *d.kidder, d.gamma, d.t_end,
                                            std::hypot(x[0], x[1], x[2])));
  }
  double worst = 0.0;
  Index missing = 0;
  for (std::size_t c = 0; c < images.size(); ++c) {
    for (const Index i : images[c]) {
      if (i < 0) {
        ++missing;
      } else {
        worst = std::max(worst, std::abs(rho[c] - rho[i]) / std::min(rho[c], rho[i]));
      }
    }
  }
  // The spheres' nodes, by their radius at t = 0.
  std::array<double, 2> radius{};
  std::array<Index, 2> count{};
  for (Index q = 0; q < mesh.num_nodes(); ++q) {
    const double r0 = std::hypot(initial.node_x[q], initial.node_y[q], initial.node_z[q]);
    for (const int k : {0, 1}) {
      if (std::abs(r0 - (k == 0 ? 0.9 : 1.0)) > 1e-6) continue;
      radius[k] += std::hypot(mesh.node_x[q], mesh.node_y[q], mesh.node_z[q]);
      ++count[k];
    }
  }
  CHECK(count == std::array<Index, 2>{1261, 1261});  // 12 n^2 + 6 n + 1
  CHECK_THAT(m1, WithinRel(m0, 1e-14));
  CHECK(missing == 0);
  CHECK(worst < 1e-12);
  CHECK_THAT(error, WithinRel(want.l1, 0.01));
  CHECK_THAT(radius[0] / count[0], WithinAbs(want.inner, 1e-5));
  CHECK_THAT(radius[1] / count[1], WithinAbs(want.outer, 1e-5));
  CHECK_THAT(entropy, WithinRel(want.entropy, 0.02));
}

}  // namespace

TEST_CASE("hydro_run: Sedov on an octant is the full cube's", "[app][integration]") {
  // Task 49d: with the mirror images among SP-V's velocity controls, a run
  // on a symmetric part of a domain between Symmetry walls is the run on the
  // whole. Sedov's point spike on [0, 0.6]^3 (8^3 cells) against [-0.6,
  // 0.6]^3 (16^3, 8 times the energy) to t = 0.1: 1.4e-13 apart in density
  // at order 2 (2.4e-2 without the images), 4.4e-12 at order 1.
  const int order = GENERATE(1, 2);
  CAPTURE(order);
  const auto run_cube = [&](bool full) {
    const int n = full ? 16 : 8;
    const double lo = full ? -0.6 : 0.0;
    json deck = read_deck_json("spherical/sedov_cube_20");
    deck["mesh"]["cells"] = {n, n, n};
    deck["mesh"]["min"] = {lo, lo, lo};
    deck["mesh"]["max"] = {0.6, 0.6, 0.6};
    deck["initial"]["energy_spike"]["energy"] = 0.106384 * (full ? 8.0 : 1.0);
    deck["time"] = {{"t_end", 0.1}};
    deck["scheme"] = {{"order", order}};
    const std::string name = std::string("octant_") + (full ? "full" : "part");
    const auto path =
        (std::filesystem::temp_directory_path() / ("hydro_test_" + name + ".json")).string();
    std::ofstream(path) << deck.dump();
    const json dump = run_hydro_deck(path, name);
    std::filesystem::remove(path);
    return dump;
  };
  const json part = run_cube(false), full = run_cube(true);
  CHECK(part["steps"] == full["steps"]);
  // The cells with positive coordinates: centroid and density.
  const auto keyed = [](const json& dump) {
    const auto& cells = dump["cells"];
    const auto x = cells["centroid_x"].get<std::vector<double>>();
    const auto y = cells["centroid_y"].get<std::vector<double>>();
    const auto z = cells["centroid_z"].get<std::vector<double>>();
    const auto rho = cells["density"].get<std::vector<double>>();
    std::vector<std::array<double, 4>> in;
    for (std::size_t c = 0; c < x.size(); ++c) {
      if (x[c] > 0.0 && y[c] > 0.0 && z[c] > 0.0) in.push_back({x[c], y[c], z[c], rho[c]});
    }
    return in;
  };
  const auto a = keyed(part), b = keyed(full);
  REQUIRE(a.size() == 512);
  REQUIRE(b.size() == 512);
  double worst = 0.0;
  for (const auto& c : a) {
    const auto distance = [&](const std::array<double, 4>& d) {
      return std::hypot(d[0] - c[0], d[1] - c[1], d[2] - c[2]);
    };
    const auto near = std::min_element(b.begin(), b.end(), [&](const auto& p, const auto& q) {
      return distance(p) < distance(q);
    });
    CHECK(distance(*near) < 1e-9);
    worst = std::max(worst, std::abs((*near)[3] - c[3]) / c[3]);
  }
  INFO("largest relative density difference " << worst);
  CHECK(worst < 1e-10);
}

// Two cases, so ctest runs them side by side (order 2 ~2 min at one thread).
TEST_CASE("hydro_run: Kidder's shell on the eighth shell to tau_1, 10 x 40, order 1",
          "[app][integration]") {
  check_kidder_shell({1, 6.553e-3, 0.44214, 0.49800, 0.1868});
}
TEST_CASE("hydro_run: Kidder's shell on the eighth shell to tau_1, 10 x 40, order 2",
          "[app][integration]") {
  check_kidder_shell({2, 4.599e-3, 0.44858, 0.49877, 0.0167});
}

TEST_CASE("thin_slab_warnings: a thin extrusion warns, cubic cells do not", "[io]") {
  // 100x1x1 cells of [0,1]x[0,0.01]x[0,0.005]: dx = 0.01, z only half as wide.
  StructuredMeshSpec thin{100, 1, 1, 0.0, 1.0, 0.0, 0.01, 0.0, 0.005};
  const auto w = thin_slab_warnings(thin);
  REQUIRE(w.size() == 1);
  CHECK_THAT(w[0], ContainsSubstring("in z"));

  // Cubic cells, as in the Noh test.
  CHECK(thin_slab_warnings({100, 1, 1, 0.0, 1.0, 0.0, 0.01, 0.0, 0.01}).empty());
  // No single-cell direction (the Sod slab), or no multi-cell one.
  CHECK(thin_slab_warnings({100, 2, 2, 0.0, 1.0, 0.0, 0.002, 0.0, 0.002}).empty());
  CHECK(thin_slab_warnings({1, 1, 1, 0.0, 1.0, 0.0, 0.1, 0.0, 0.5}).empty());

  // Read from a deck.
  json j = small_deck();
  j["mesh"]["max"] = {1, 0.25, 0.1};
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.warnings.size() == 1);
  CHECK_THAT(d.warnings[0], ContainsSubstring("thin slab"));
}

TEST_CASE("initial_state: regions override the background", "[app]") {
  const HydroState s = hydro::app::initial_state(parse_deck(small_deck().dump()));
  REQUIRE(s.mesh.num_cells() == 4);
  const double cell_volume = 0.25 * 0.25 * 0.25;
  for (Index c = 0; c < 4; ++c) {
    INFO("cell " << c);
    const bool left = c < 2;
    const double rho = left ? 1.0 : 0.125;
    const double eps = left ? 1.0 / (0.4 * 1.0) : 0.1 / (0.4 * 0.125);
    const double u = left ? 0.5 : 0.0;
    CHECK_THAT(s.mass[c], WithinRel(rho * cell_volume, 1e-14));
    CHECK(s.vel_x[c] == u);
    CHECK_THAT(s.total_energy[c], WithinRel(eps + 0.5 * u * u, 1e-14));
  }
}

TEST_CASE("run: ends exactly at t_end; max_steps stops it", "[app]") {
  json j = small_deck();
  j["output"] = {{"log_every", 1}};
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(j.dump()), log);
  CHECK(r.t == 0.2);
  CHECK(r.steps > 1);
  CHECK_THAT(log.str(), ContainsSubstring("step 1 "));
  CHECK_THAT(log.str(), ContainsSubstring("done: " + std::to_string(r.steps) + " steps"));

  j["time"]["max_steps"] = 2;
  std::ostringstream quiet;
  CHECK_THROWS_WITH(hydro::app::run(parse_deck(j.dump()), quiet),
                    ContainsSubstring("max_steps = 2"));
}

TEST_CASE("run: a failing step reports where it failed", "[app]") {
  // A cold gas at rest with no dt_initial: nothing bounds the first dt.
  json j = small_deck();
  j["initial"] = {{"background", {{"density", 1.0}, {"pressure", 0.0}}}};
  std::ostringstream log;
  CHECK_THROWS_WITH(hydro::app::run(parse_deck(j.dump()), log),
                    ContainsSubstring("step 1 from t = 0"));
}

TEST_CASE("run: the entropy limiter gets Woodward-Colella through in Euler mode", "[app]") {
  // Task 39b (decisions.md, "Second-order extension"). Woodward-Colella on
  // 125 x 1 x 1 in Euler mode, order-2 hydro and remap: at the collision of
  // the two blast waves the second-order stage drained the last cold cell
  // between them (cell 85) to a negative internal energy at step 409, and
  // Task 39 redid that step at first order. The entropy limiter sets that
  // cell's velocity reconstruction to first order in steps 405-410 (11
  // cell-stages: both stages of each but step 405's first, since Task 42's
  // FCR; 12 before), and the run reaches t_end with no step redone,
  // conserving mass and total energy (walls at both ends).
  json j = read_deck_json("amr/woodward_colella_125");
  j["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
  j["output"] = {{"log_every", 0}};
  const Deck d = parse_deck(j.dump());
  std::ostringstream log;
  const auto r = hydro::app::run(d, log);
  CHECK(r.t == 0.038);
  CHECK(r.first_order_steps == 0);
  CHECK(r.entropy_limited == 11);
  CHECK_THAT(log.str(), ContainsSubstring(", 11 cell-stages with the velocity reconstruction set "
                                          "to first order by the entropy limiter\n"));
  CHECK_THAT(log.str(), !ContainsSubstring("redone at first order"));
  const HydroState start = hydro::app::initial_state(d);
  double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
  for (Index c = 0; c < start.mesh.num_cells(); ++c) {
    m0 += start.mass[c];
    e0 += start.mass[c] * start.total_energy[c];
    m1 += r.state.mass[c];
    e1 += r.state.mass[c] * r.state.total_energy[c];
  }
  CHECK_THAT(m1, WithinRel(m0, 1e-13));
  CHECK_THAT(e1, WithinRel(e0, 1e-13));
}

TEST_CASE("run: a second-order step that fails is redone at first order", "[app]") {
  // Task 39 (decisions.md, "Numerical failure policy"), with a new trigger
  // since the entropy limiter got Woodward-Colella's Euler runs through (Task
  // 39b): Woodward-Colella on 125 x 1 x 1 at order 2 unlimited (no SP-V, so
  // no entropy limiter either) and CFL 1.5, to t = 0.001. At the edge of the
  // left blast the first two second-order steps fail (the predictor tangles
  // cell 13, then leaves cell 14 with a negative internal energy); each is
  // redone at first order, logged and counted, and the run reaches t_end,
  // conserving mass and total energy (walls at both ends). Only numerical
  // failures are retried: a boundary law outside its domain still fails the
  // step ("run: the steps see the time, through a pressure law").
  json j = read_deck_json("amr/woodward_colella_125");
  j["scheme"] = {{"order", 2}, {"limiter", "none"}};
  j["time"]["cfl"] = 1.5;
  j["time"]["t_end"] = 0.001;
  j["output"] = {{"log_every", 0}};
  const Deck d = parse_deck(j.dump());
  std::ostringstream log;
  const auto r = hydro::app::run(d, log);
  CHECK(r.t == 0.001);
  CHECK(r.first_order_steps == 2);
  CHECK_THAT(log.str(), ContainsSubstring("step 1 from t = 0 redone at first order: "
                                          "cell 13 has non-positive volume"));
  CHECK_THAT(log.str(), ContainsSubstring("step 2 from t = 0.000320713 redone at first order: "
                                          "cell 14 has negative internal energy"));
  CHECK_THAT(log.str(), ContainsSubstring(", 2 steps redone at first order\n"));
  const HydroState start = hydro::app::initial_state(d);
  double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
  for (Index c = 0; c < start.mesh.num_cells(); ++c) {
    m0 += start.mass[c];
    e0 += start.mass[c] * start.total_energy[c];
    m1 += r.state.mass[c];
    e1 += r.state.mass[c] * r.state.total_energy[c];
  }
  CHECK_THAT(m1, WithinRel(m0, 1e-13));
  CHECK_THAT(e1, WithinRel(e0, 1e-13));

  // A step that fails at first order too fails the run, with both errors:
  // Sod at cfl 6, whose first step leaves a cell with a negative internal
  // energy at either order (the first-order result checked at once).
  json sod = read_deck_json("sod");
  sod["time"]["cfl"] = 6.0;
  sod["scheme"] = {{"order", 2}};
  CHECK_THROWS_WITH(hydro::app::run(parse_deck(sod.dump()), log),
                    ContainsSubstring("step 1 from t = 0 failed: cell ") &&
                        ContainsSubstring("(redone at first order; at second order: cell "));
}

TEST_CASE("run: a second-order step whose result fails is redone at first order", "[app]") {
  // Task 39c (decisions.md, "Numerical failure policy"): Sod (100 x 2 x 2) at
  // order 2 and CFL 2. The first second-order step goes through, but its
  // result has a tangled cell (201), which until Task 39c only the next
  // step's timestep controller saw, outside the retry, and the run failed
  // there. The step's result is now checked inside the retry: step 1 is
  // redone at first order, logged and counted, and the run reaches t_end,
  // conserving mass and total energy (no wave reaches the outflow ends).
  json j = read_deck_json("sod");
  j["scheme"] = {{"order", 2}};
  j["time"]["cfl"] = 2.0;
  j["output"] = {{"log_every", 0}};
  const Deck d = parse_deck(j.dump());

  // The failure is in the step's result, not inside the step.
  const hydro::eos::IdealGasEOS eos(d.gamma);
  HydroState s = hydro::app::initial_state(d);
  const double dt = hydro::timestep::stable_dt(s, eos, {}, d.dt_initial, d.timestep);
  CHECK_NOTHROW(hydro::lagrangian::scheme_step(s, d.boundaries, eos, 0.0, dt, d.scheme));
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  CHECK_THROWS_AS(hydro::lagrangian::cell_thermo(s, faces, eos),
                  hydro::lagrangian::NumericalFailure);
  CHECK_THROWS_WITH(hydro::lagrangian::cell_thermo(s, faces, eos),
                    ContainsSubstring("cell 201 has non-positive volume"));

  std::ostringstream log;
  const auto r = hydro::app::run(d, log);
  CHECK(r.t == 0.2);
  CHECK(r.first_order_steps == 1);
  CHECK_THAT(log.str(), ContainsSubstring("step 1 from t = 0 redone at first order: "
                                          "cell 201 has non-positive volume"));
  CHECK_THAT(log.str(), ContainsSubstring(", 1 step redone at first order\n"));
  const HydroState start = hydro::app::initial_state(d);
  double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
  for (Index c = 0; c < start.mesh.num_cells(); ++c) {
    m0 += start.mass[c];
    e0 += start.mass[c] * start.total_energy[c];
    m1 += r.state.mass[c];
    e1 += r.state.mass[c] * r.state.total_energy[c];
  }
  CHECK_THAT(m1, WithinRel(m0, 1e-13));
  CHECK_THAT(e1, WithinRel(e0, 1e-13));
}

TEST_CASE("run: probes trace cells and nodes, and change nothing", "[app]") {
  const Deck deck = parse_deck(small_deck().dump());
  std::ostringstream log, quiet, trace;
  const auto plain = hydro::app::run(deck, log);
  hydro::app::Probes probes{{1, 3}, {7}, &trace};
  const auto probed = hydro::app::run(deck, quiet, probes);
  CHECK(probed.steps == plain.steps);
  CHECK(probed.state.vel_x == plain.state.vel_x);
  CHECK(probed.state.total_energy == plain.state.total_energy);
  CHECK(probed.state.mesh.node_x == plain.state.mesh.node_x);

  std::vector<json> lines;
  std::istringstream in(trace.str());
  for (std::string line; std::getline(in, line);) lines.push_back(json::parse(line));
  // Cells 1 and 3, then node 7, at step 0 and after every step.
  REQUIRE(lines.size() == 3 * static_cast<std::size_t>(plain.steps + 1));
  CHECK(lines[0]["cell"] == 1);
  CHECK(lines[1]["cell"] == 3);
  CHECK(lines[2]["node"] == 7);
  // Step 0 is the initial state: cell 1 is in the left region, cell 3 not.
  CHECK(lines[0]["step"] == 0);
  CHECK(lines[0]["dt"] == 0.0);
  CHECK_THAT(lines[0]["density"].get<double>(), WithinRel(1.0, 1e-14));
  CHECK_THAT(lines[0]["velocity"][0].get<double>(), WithinRel(0.5, 1e-14));
  CHECK_THAT(lines[0]["internal_energy"].get<double>(), WithinRel(1.0 / 0.4, 1e-14));
  CHECK_THAT(lines[1]["pressure"].get<double>(), WithinRel(0.1, 1e-14));
  CHECK_THAT(lines[1]["sound_speed"].get<double>(), WithinRel(std::sqrt(1.4 * 0.1 / 0.125), 1e-14));
  CHECK(lines[2]["velocity"].is_null());
  const json& last = lines.back();
  CHECK(last["step"] == plain.steps);
  CHECK(last["t"] == plain.t);
  CHECK(last["position"][0] == plain.state.mesh.node_x[7]);
  CHECK(last["velocity"].size() == 3);
  CHECK(lines[lines.size() - 3]["velocity"][0] == plain.state.vel_x[1]);
}

TEST_CASE("run: a probed id outside the mesh is rejected", "[app]") {
  const Deck deck = parse_deck(small_deck().dump());  // 4 cells, 5x2x2 nodes
  std::ostringstream log, trace;
  CHECK_THROWS_AS(hydro::app::run(deck, log, {{4}, {}, &trace}), std::invalid_argument);
  CHECK_THROWS_WITH(hydro::app::run(deck, log, {{4}, {}, &trace}),
                    ContainsSubstring("probe: cell 4 is not in [0, 4)"));
  CHECK_THROWS_WITH(hydro::app::run(deck, log, {{}, {20}, &trace}),
                    ContainsSubstring("probe: node 20 is not in [0, 20)"));
  CHECK_THROWS_WITH(hydro::app::run(deck, log, {{-1}, {}, nullptr}),
                    ContainsSubstring("probe: cell -1"));
  CHECK(trace.str().empty());
}

TEST_CASE("hydro_run: --probe matches the dump, and leaves it unchanged", "[app][integration]") {
  const auto dir = std::filesystem::temp_directory_path();
  const auto deck_path = (dir / "hydro_test_probe_deck.json").string();
  const auto plain_path = (dir / "hydro_test_probe_plain.json").string();
  const auto probed_path = (dir / "hydro_test_probe_probed.json").string();
  const auto trace_path = (dir / "hydro_test_probe_trace.jsonl").string();
  json deck = small_deck();
  deck["scheme"] = {{"order", 2}};
  std::ofstream(deck_path) << deck.dump();
  const std::string exe = std::string("\"") + HYDRO_RUN_EXE + "\" \"" + deck_path + "\" ";
  const auto run = [&](const std::string& args) {
    return std::system((exe + args + " > /dev/null 2>&1").c_str());
  };
  REQUIRE(run("\"" + plain_path + "\"") == 0);
  REQUIRE(run("\"" + probed_path + "\" --probe 2 --probe-node 11 --probe 0 --probe-out \"" +
              trace_path + "\"") == 0);

  const auto slurp = [](const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  CHECK(slurp(plain_path) == slurp(probed_path));

  const json dump = json::parse(slurp(plain_path));
  std::vector<json> lines;
  std::ifstream in(trace_path);
  for (std::string line; std::getline(in, line);) lines.push_back(json::parse(line));
  REQUIRE(lines.size() == 3 * static_cast<std::size_t>(dump["steps"].get<long>() + 1));
  const std::size_t n = lines.size();
  const json& node = lines[n - 1];
  CHECK(node["node"] == 11);
  CHECK(node["step"] == dump["steps"]);
  CHECK(node["t"] == dump["t"]);
  CHECK(node["position"][0] == dump["nodes"]["x"][11]);
  CHECK(node["position"][1] == dump["nodes"]["y"][11]);
  CHECK(node["position"][2] == dump["nodes"]["z"][11]);
  for (const json& cell : {lines[n - 3], lines[n - 2]}) {
    const int c = cell["cell"];
    INFO("cell " << c);
    const json& cells = dump["cells"];
    CHECK(cell["t"] == dump["t"]);
    CHECK(cell["centroid"][0] == cells["centroid_x"][c]);
    CHECK(cell["centroid"][1] == cells["centroid_y"][c]);
    CHECK(cell["centroid"][2] == cells["centroid_z"][c]);
    CHECK(cell["volume"] == cells["volume"][c]);
    CHECK(cell["mass"] == cells["mass"][c]);
    CHECK(cell["density"] == cells["density"][c]);
    CHECK(cell["velocity"][0] == cells["velocity_x"][c]);
    CHECK(cell["velocity"][1] == cells["velocity_y"][c]);
    CHECK(cell["velocity"][2] == cells["velocity_z"][c]);
    CHECK(cell["pressure"] == cells["pressure"][c]);
    CHECK(cell["internal_energy"] == cells["internal_energy"][c]);
  }
  CHECK(lines[n - 3]["cell"] == 2);
  CHECK(lines[n - 2]["cell"] == 0);

  // A bad id: out of the mesh (a failed run), or not an id (a usage error).
  CHECK(run("\"" + probed_path + "\" --probe 4") != 0);
  CHECK(run("\"" + probed_path + "\" --probe-node 20") != 0);
  CHECK(run("\"" + probed_path + "\" --probe -1") != 0);
  CHECK(run("\"" + probed_path + "\" --probe 1x") != 0);
  CHECK(run("\"" + probed_path + "\" --probe") != 0);
  CHECK(run("\"" + probed_path + "\" --probes 1") != 0);
  for (const auto& p : {deck_path, plain_path, probed_path, trace_path}) {
    std::filesystem::remove(p);
  }
}

TEST_CASE("hydro_run: the same dump at 1, 2 and 4 threads", "[app][integration]") {
  // Task 29: OpenMP threads change nothing in the dumps (every sum in the
  // serial order, only min/max reductions). Small decks covering every path
  // of the step: order 1; order 2 with SP-V, pressure boundaries and walls
  // (Kidder); a polar axis with outflow (Guderley); an energy source,
  // unlimited (Taylor-Green). And a failing run reports the same cell (the
  // lowest, as serially) at every thread count. A build without OpenMP runs
  // each serially, and the test still holds. Since Task 34 the decks are on
  // the forest, Guderley's on the structured mesh: both producers. Since
  // Task 36, Sod in Euler mode (the remap). Since Task 39b, a run where the
  // entropy limiter fires.
  const auto dir = std::filesystem::temp_directory_path();
  const auto slurp = [](const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  // Runs the deck at 1, 2 and 4 threads; returns the dumps, or with `fails`
  // the error output of each run, which must exit non-zero.
  const auto run_threads = [&](const std::string& name, json deck, bool fails = false) {
    const auto deck_path = (dir / ("hydro_test_threads_" + name + ".json")).string();
    deck["output"] = {{"path", (dir / ("hydro_test_threads_" + name + "_dump.json")).string()},
                      {"log_every", 0}};
    std::ofstream(deck_path) << deck.dump();
    std::vector<std::string> outputs;
    for (const int threads : {1, 2, 4}) {
      const auto out_path =
          (dir / ("hydro_test_threads_" + name + "_" + std::to_string(threads))).string();
      const auto err_path = out_path + ".err";
      std::filesystem::remove(out_path);
      const std::string cmd = "OMP_NUM_THREADS=" + std::to_string(threads) + " \"" +
                              HYDRO_RUN_EXE + "\" \"" + deck_path + "\" \"" + out_path +
                              "\" > /dev/null 2> \"" + err_path + "\"";
      const int status = std::system(cmd.c_str());
      INFO(name << " at " << threads << " threads: " << slurp(err_path));
      if (fails) {
        CHECK(status != 0);
        outputs.push_back(slurp(err_path));
      } else {
        REQUIRE(status == 0);
        outputs.push_back(slurp(out_path));
      }
      std::filesystem::remove(out_path);
      std::filesystem::remove(err_path);
    }
    std::filesystem::remove(deck_path);
    return outputs;
  };
  const auto check_same = [](const std::vector<std::string>& outputs) {
    REQUIRE(outputs.size() == 3);
    CHECK(!outputs[0].empty());
    CHECK(outputs[1] == outputs[0]);
    CHECK(outputs[2] == outputs[0]);
  };

  SECTION("Sod, order 1") {
    json deck = read_deck_json("sod");
    deck["time"]["t_end"] = 0.05;  // 48 steps
    check_same(run_threads("sod", deck));
  }
  SECTION("Kidder, order 2 with SP-V") {
    json deck = read_deck_json("convergence/kidder_10");
    deck["mesh"]["cells"] = {4, 10, 1};
    deck["scheme"] = {{"order", 2}, {"limiter", "sp-v"}};
    deck["time"]["t_end"] = 0.02;  // 16 steps
    check_same(run_threads("kidder", deck));
  }
  SECTION("Guderley, order 2 with SP-V, a polar axis") {
    json deck = read_deck_json("convergence/guderley_50");
    deck["mesh"]["cells"] = {15, 6, 1};
    deck["scheme"] = {{"order", 2}, {"limiter", "sp-v"}};
    deck["initial"]["radial_profile"] = std::string(ORACLE_DATA_DIR) + "/guderley.json";
    deck["time"]["t_end"] = 0.3;  // 24 steps
    check_same(run_threads("guderley", deck));
  }
  SECTION("Taylor-Green, order 2 unlimited, an energy source") {
    json deck = read_deck_json("taylor_green");
    deck["mesh"]["cells"] = {8, 8, 1};
    deck["time"]["t_end"] = 0.2;  // 13 steps
    check_same(run_threads("taylor_green", deck));
  }
  SECTION("Sod in Euler mode, second-order remap") {
    // Task 36: the remap after every step (face fluxes, gathers per cell,
    // the FCR's coefficients, only min/max and count reductions).
    json deck = read_deck_json("sod");
    deck["scheme"] = {{"order", 2}};
    deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    deck["time"]["t_end"] = 0.05;  // 28 steps
    check_same(run_threads("sod_euler", deck));
  }
  SECTION("Sod with static AMR regions, order 2") {
    // Task 37: regrids (p4est, the preprocessing remap, the AMR remap).
    json deck = read_deck_json("sod");
    deck["scheme"] = {{"order", 2}};
    deck["time"]["t_end"] = 0.05;
    deck["amr"] = json::parse(R"({"stride": 5, "regions": [
        {"min": [0.4, -1, -1], "max": [0.6, 1, 1], "level": 1, "until": 0.03}]})");
    check_same(run_threads("sod_amr", deck));
  }
  SECTION("Sod-AMR by the Ao2 criterion, order 2") {
    // Task 38: the criterion (least-squares and Green gradients) and the
    // initial adaptation.
    json deck = read_deck_json("amr/sod_amr");
    deck["time"]["t_end"] = 0.03;
    check_same(run_threads("sod_ao2", deck));
  }
  SECTION("Sod Euler-AMR by the Ao2 criterion, order 2") {
    // Task 39: regrids of the Euler mesh, the remap back to the new mesh.
    json deck = read_deck_json("amr/sod_amr");
    deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    deck["time"]["t_end"] = 0.03;
    check_same(run_threads("sod_ao2_euler", deck));
  }
  SECTION("Woodward-Colella in Euler mode, the entropy limiter firing") {
    // Task 39b: the limiter's per-cell rates and flags, its count (an
    // integer reduction) and the solves it redoes, in all 11 of its stages
    // by t = 0.026 (12 before Task 42's FCR).
    json deck = read_deck_json("amr/woodward_colella_125");
    deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    deck["time"]["t_end"] = 0.026;
    deck["output"] = {{"log_every", 0}};
    std::ostringstream log;
    CHECK(hydro::app::run(parse_deck(deck.dump()), log).entropy_limited == 11);
    check_same(run_threads("wc_euler", deck));
  }
  SECTION("a failing run names the same cell") {
    // Sod at cfl 3 tangles in step 2: structured cell 50, and its copies 150,
    // 250 and 350 (the flow is uniform in y and z), in other threads' cells.
    // The run names the lowest of them in the deck's numbering.
    json deck = read_deck_json("sod");
    deck["time"]["cfl"] = 3.0;
    const std::vector<Index> cell = structured_order(deck).cells;
    const Index first = std::min({cell[50], cell[150], cell[250], cell[350]});
    const auto errors = run_threads("sod_tangled", deck, true);
    check_same(errors);
    CHECK_THAT(errors[0], ContainsSubstring("step 2 "));
    CHECK_THAT(errors[0], ContainsSubstring("cell " + std::to_string(first) +
                                            " has non-positive volume"));
  }
}

TEST_CASE("hydro_run: Sod against the exact solution", "[app][integration]") {
  // First integration milestone (v0.1): decks/sod.json (100x2x2 cells, the
  // slab of the lagrangian_step Sod test, dt from the controller) run by the
  // hydro_run executable, its dump compared with tests/oracle_data/sod.json.
  // Measured: 211 steps, L1 density error 0.0195 (0.0202 with the fixed
  // dt = 5e-4 of the lagrangian_step test).
  const json dump = run_hydro("sod");
  const json oracle = read_oracle("sod");
  REQUIRE(oracle["t"].get<double>() == 0.2);
  CHECK(dump["t"].get<double>() == 0.2);
  const auto& cells = dump["cells"];
  const auto volume = cells["volume"].get<std::vector<double>>();
  const auto mass = cells["mass"].get<std::vector<double>>();
  const auto rho = cells["density"].get<std::vector<double>>();
  const auto vy = cells["velocity_y"].get<std::vector<double>>();
  const auto vz = cells["velocity_z"].get<std::vector<double>>();
  REQUIRE(rho.size() == 400);
  CHECK(dump["nodes"]["x"].size() == 101 * 3 * 3);
  for (std::size_t c = 0; c < rho.size(); ++c) {
    INFO("cell " << c);
    CHECK_THAT(vy[c], WithinAbs(0.0, 1e-12));
    CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    CHECK_THAT(rho[c], WithinRel(mass[c] / volume[c], 1e-12));
  }
  // The sum over the 4 columns' cells, so the mean of their L1 errors.
  const double l1 = l1_density_error(dump, oracle, 0.02 * 0.02);
  INFO("L1 density error " << l1);
  CHECK(l1 < 0.021);
}

TEST_CASE("hydro_run: Sod at second order stays 1D", "[app][integration]") {
  // decks/sod.json with scheme.order = 2 (predictor-corrector, SP-V). The
  // 100x2x2 slab's flow must stay exactly 1D: no transverse velocity and the
  // same state in the 4 cells of every column. SP-V is built for this, but
  // only if round-off V_c count as zero in its projection (limiter.hpp):
  // with exact-zero tests the columns drifted 1e-4 apart. Measured: 212
  // steps, L1 density error 0.0072 (first order: 0.0195).
  json deck = read_deck_json("sod");
  deck["scheme"] = {{"order", 2}};
  const auto deck_path =
      (std::filesystem::temp_directory_path() / "hydro_test_sod_order2.json").string();
  {
    std::ofstream out(deck_path);
    out << deck.dump();
  }
  const json dump = run_hydro_deck(deck_path, "sod_order2");
  std::filesystem::remove(deck_path);
  CHECK(dump["t"].get<double>() == 0.2);
  const auto& cells = dump["cells"];
  const auto rho = cells["density"].get<std::vector<double>>();
  const auto vx = cells["velocity_x"].get<std::vector<double>>();
  const auto vy = cells["velocity_y"].get<std::vector<double>>();
  const auto vz = cells["velocity_z"].get<std::vector<double>>();
  REQUIRE(rho.size() == 400);
  const std::vector<Index> cell = structured_order(deck).cells;
  for (std::size_t s = 0; s < rho.size(); ++s) {
    const Index c = cell[s];
    INFO("cell " << c);
    CHECK_THAT(vy[c], WithinAbs(0.0, 1e-12));
    CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    // Structured cell (i, j, k) is s = i + 100 (j + 2 k); compare with (i, 0, 0).
    CHECK_THAT(rho[c], WithinRel(rho[cell[s % 100]], 1e-12));
    CHECK_THAT(vx[c], WithinAbs(vx[cell[s % 100]], 1e-12));
  }
  const double l1 = l1_density_error(dump, read_oracle("sod"), 0.02 * 0.02);
  INFO("L1 density error " << l1);
  CHECK(l1 < 0.008);
}

TEST_CASE("hydro_run: planar Noh against the exact solution", "[app][integration]") {
  // decks/noh.json: cold gas (gamma = 5/3, rho = 1, u = -1) on 100x1x1 cubic
  // cells of [0,1]x[0,0.01]x[0,0.01], wall at x = 0, outflow at x = 1 (which
  // moves with the inflow, to x = 0.4 at t = 0.6), dt^0 = 1e-4, compared with
  // tests/oracle_data/noh.json: shock at x = 0.2, rho = 4, eps = 1/2 and
  // u = 0 behind it. Measured: 856 steps, plateau rho 3.990-4.001 and eps
  // 0.4999-0.5013 on [0.04, 0.18], wall heating in the cells at the wall
  // (rho 2.51, 3.64), L1 density error 0.0194 (0.0188 with the fixed
  // dt = 5e-4 of the lagrangian_step Noh test).
  const json dump = run_hydro("noh");
  const json oracle = read_oracle("noh");
  REQUIRE(oracle["t"].get<double>() == 0.6);
  CHECK(dump["t"].get<double>() == 0.6);
  const auto& cells = dump["cells"];
  const auto x = cells["centroid_x"].get<std::vector<double>>();
  const auto mass = cells["mass"].get<std::vector<double>>();
  const auto rho = cells["density"].get<std::vector<double>>();
  const auto u = cells["velocity_x"].get<std::vector<double>>();
  const auto vy = cells["velocity_y"].get<std::vector<double>>();
  const auto vz = cells["velocity_z"].get<std::vector<double>>();
  const auto eps = cells["internal_energy"].get<std::vector<double>>();
  REQUIRE(rho.size() == 100);

  // Neither the wall nor the cold outflow (P* = 0) does work: the total
  // energy stays that of the inflow, sum m |u|^2 / 2.
  double e0 = 0.0, e = 0.0;
  for (std::size_t c = 0; c < rho.size(); ++c) {
    e0 += 0.5 * mass[c];
    e += mass[c] * (eps[c] + 0.5 * (u[c] * u[c] + vy[c] * vy[c] + vz[c] * vz[c]));
  }
  CHECK_THAT(e, WithinRel(e0, 1e-12));

  for (std::size_t c = 0; c < rho.size(); ++c) {
    INFO("cell " << c << " at x = " << x[c]);
    CHECK_THAT(vy[c], WithinAbs(0.0, 1e-12));
    CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    if (x[c] > 0.04 && x[c] < 0.18) {
      CHECK_THAT(rho[c], WithinRel(4.0, 0.01));
      CHECK_THAT(eps[c], WithinRel(0.5, 0.01));
      CHECK_THAT(u[c], WithinAbs(0.0, 1e-4));
    }
    if (x[c] > 0.25) {
      CHECK_THAT(rho[c], WithinRel(1.0, 1e-10));
      CHECK_THAT(u[c], WithinAbs(-1.0, 1e-10));
    }
  }
  const double l1 = l1_density_error(dump, oracle, 0.01 * 0.01);
  INFO("L1 density error " << l1);
  CHECK(l1 < 0.021);
}

TEST_CASE("hydro_run: Saltzman piston against the exact solution", "[app][integration]") {
  // decks/saltzman.json: cold gas (gamma = 5/3, rho = 1) at rest on Saltzman's
  // skewed 100x10x1 mesh of [0,1]x[0,0.1]x[0,0.01], pushed by a piston at
  // u = 1 from x = 0, walls elsewhere, dt^0 = 1e-4, compared with
  // tests/oracle_data/saltzman.json: piston at x = 0.6, shock at x = 0.8,
  // rho = 4, u = 1, eps = 1/2 between them. First order on this mesh gives a
  // shock front tilted along the initial skew and a density overshoot where
  // it meets the top wall, so the checks are on averages and bounds.
  // Measured: 1052 steps (2 min in a Debug build, 11 s optimized); shock in
  // rows 0-9 between x = 0.789 and 0.811; on [0.65, 0.75] rho 3.87-4.22 per
  // cell, mass-weighted means rho 4.009, u 0.998, eps 0.504; total energy
  // 7.907e-4 vs the exact piston work 8e-4 (-1.2%, start-up heating at the
  // piston); gas ahead of x = 0.85 untouched (|u| < 5e-12); L1 density
  // error 0.0454.
  const json dump = run_hydro("saltzman");
  const json oracle = read_oracle("saltzman");
  REQUIRE(oracle["t"].get<double>() == 0.6);
  CHECK(dump["t"].get<double>() == 0.6);
  const auto& cells = dump["cells"];
  const auto x = cells["centroid_x"].get<std::vector<double>>();
  const auto mass = cells["mass"].get<std::vector<double>>();
  const auto rho = cells["density"].get<std::vector<double>>();
  const auto u = cells["velocity_x"].get<std::vector<double>>();
  const auto vy = cells["velocity_y"].get<std::vector<double>>();
  const auto vz = cells["velocity_z"].get<std::vector<double>>();
  const auto eps = cells["internal_energy"].get<std::vector<double>>();
  const std::size_t nx = 100, ny = 10;
  REQUIRE(rho.size() == nx * ny);

  // The piston does work P u A t = (4/3) t (0.1 x 0.01) on gas that starts
  // with none.
  double e = 0.0;
  for (std::size_t c = 0; c < rho.size(); ++c) {
    e += mass[c] * (eps[c] + 0.5 * (u[c] * u[c] + vy[c] * vy[c] + vz[c] * vz[c]));
  }
  CHECK_THAT(e, WithinRel(4.0 / 3.0 * 0.6 * 0.1 * 0.01, 0.02));

  double m_sum = 0.0, rho_sum = 0.0, u_sum = 0.0, eps_sum = 0.0;
  for (std::size_t c = 0; c < rho.size(); ++c) {
    INFO("cell " << c << " at x = " << x[c]);
    CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    if (x[c] > 0.65 && x[c] < 0.75) {
      CHECK_THAT(rho[c], WithinRel(4.0, 0.07));
      m_sum += mass[c];
      rho_sum += mass[c] * rho[c];
      u_sum += mass[c] * u[c];
      eps_sum += mass[c] * eps[c];
    }
    if (x[c] > 0.85) {
      CHECK_THAT(rho[c], WithinRel(1.0, 1e-5));
      CHECK_THAT(u[c], WithinAbs(0.0, 1e-10));
      CHECK_THAT(vy[c], WithinAbs(0.0, 1e-10));
    }
  }
  CHECK_THAT(rho_sum / m_sum, WithinRel(4.0, 0.01));
  CHECK_THAT(u_sum / m_sum, WithinRel(1.0, 0.01));
  CHECK_THAT(eps_sum / m_sum, WithinRel(0.5, 0.02));

  // Shock position in each row (structured cells j*nx + i): the last cell
  // with rho > 2.5 and the next one bracket it, within 2 initial cells of
  // x = 0.8.
  const std::vector<Index> cell = structured_order(read_deck_json("saltzman")).cells;
  for (std::size_t j = 0; j < ny; ++j) {
    std::size_t last = 0;
    for (std::size_t i = 0; i < nx; ++i) {
      if (rho[cell[j * nx + i]] > 2.5) last = i;
    }
    INFO("row " << j);
    REQUIRE(last + 1 < nx);
    CHECK(x[cell[j * nx + last]] > 0.78);
    CHECK(x[cell[j * nx + last + 1]] < 0.82);
  }

  const double l1 = l1_density_error(dump, oracle, 0.1 * 0.01);
  INFO("L1 density error " << l1);
  CHECK(l1 < 0.05);
}

namespace {

// Runs a LeBlanc deck (gamma = 5/3, (rho, eps) = (1, 0.1) for x < 3 and
// (1e-3, 1e-7) beyond, walls at x = 0 and 9, to t = 6; slab cross-section
// `area`) at both orders through hydro_run, compared with
// tests/oracle_data/leblanc.json: contact at 6.731, shock at 7.975, rho
// 4e-3 between them. Checks conservation, a 1D flow, no eps below the cold
// gas's, untouched gas ahead of the shock, the shock (last crossing of rho
// = 2.5e-3, as convergence.py) and the shocked plateau's density against
// the measured values, and order 2's L1 below order 1's (gate item 3).
void check_leblanc(const std::string& deck_name, std::size_t num_cells, double area,
                   const std::array<double, 2>& measured_shock,
                   const std::array<double, 2>& measured_plateau) {
  const json oracle = read_oracle("leblanc");
  REQUIRE(oracle["t"].get<double>() == 6.0);
  std::array<double, 2> l1{};
  for (const int order : {1, 2}) {
    INFO("order " << order);
    json deck = read_deck_json(deck_name);
    deck["scheme"] = {{"order", order}};
    const std::string name = "leblanc_order" + std::to_string(order);
    const auto deck_path = (std::filesystem::temp_directory_path() / (name + ".json")).string();
    {
      std::ofstream out(deck_path);
      out << deck.dump();
    }
    const json dump = run_hydro_deck(deck_path, name);
    std::filesystem::remove(deck_path);
    CHECK(dump["t"].get<double>() == 6.0);
    const auto& cells = dump["cells"];
    const auto x = cells["centroid_x"].get<std::vector<double>>();
    const auto mass = cells["mass"].get<std::vector<double>>();
    const auto rho = cells["density"].get<std::vector<double>>();
    const auto u = cells["velocity_x"].get<std::vector<double>>();
    const auto vy = cells["velocity_y"].get<std::vector<double>>();
    const auto vz = cells["velocity_z"].get<std::vector<double>>();
    const auto eps = cells["internal_energy"].get<std::vector<double>>();
    REQUIRE(rho.size() == num_cells);

    // Walls do no work: mass and total energy stay the initial ones, per
    // unit cross-section 3 + 6e-3 and 0.3 + 6e-10.
    double m = 0.0, e = 0.0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      m += mass[c];
      e += mass[c] * (eps[c] + 0.5 * (u[c] * u[c] + vy[c] * vy[c] + vz[c] * vz[c]));
    }
    CHECK_THAT(m / area, WithinRel(3.006, 1e-12));
    CHECK_THAT(e / area, WithinRel(0.3 + 6e-10, 1e-12));

    // Shock position: the last crossing of rho = 2.5e-3, between the
    // centroids of the last cell above it and the next (as convergence.py).
    std::size_t last = 0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      CHECK_THAT(vy[c], WithinAbs(0.0, 1e-12));
      CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
      // The cold gas never goes below its initial eps (no negative eps).
      CHECK(eps[c] > 0.99e-7);
      if (rho[c] > 2.5e-3) last = c;
    }
    REQUIRE(last + 1 < rho.size());
    const double shock = x[last] + (rho[last] - 2.5e-3) / (rho[last] - rho[last + 1]) *
                                       (x[last + 1] - x[last]);
    // From 0.5 ahead of the shock, the gas is untouched (order 1's
    // precursor reaches 0.30 ahead of it on 225 uniform cells, order 2's
    // 0.08).
    for (std::size_t c = 0; c < rho.size(); ++c) {
      if (x[c] < shock + 0.5) continue;
      INFO("cell " << c << " at x = " << x[c]);
      CHECK(rho[c] == 1e-3);
      CHECK(u[c] == 0.0);
    }
    // Mass-weighted density of the shocked plateau: the cells from 0.2
    // behind the shock to 1 behind it.
    double m_sum = 0.0, rho_sum = 0.0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      if (x[c] > shock - 1.0 && x[c] < shock - 0.2) {
        m_sum += mass[c];
        rho_sum += mass[c] * rho[c];
      }
    }
    l1[order - 1] = l1_density_error(dump, oracle, area);
    INFO("shock at " << shock << ", plateau rho " << rho_sum / m_sum << ", L1 "
         << l1[order - 1]);
    CHECK_THAT(shock, WithinAbs(measured_shock[order - 1], 0.02));
    CHECK_THAT(rho_sum / m_sum, WithinRel(measured_plateau[order - 1], 0.02));
  }
  CHECK(l1[1] < l1[0]);
}

}  // namespace

TEST_CASE("hydro_run: LeBlanc shock tube at both orders", "[app][integration]") {
  // decks/leblanc.json (= decks/convergence/leblanc_225.json), 225x1x1
  // uniform cubic cells. Reported, not gated (Task 19b): the v0.3 gate runs
  // on the layered decks below. Measured: shock at 7.719 (order 1) and 8.220
  // (order 2), plateau rho 4.84e-3 and 4.00e-3, L1 8.86e-2 and 4.13e-2;
  // about 5 s and 25 s, optimized. The shock lags at first (it forms over a
  // few cells) and then runs too fast: start-up entropy in the one heavy
  // cell behind the contact holds the contact pressure too high (u 0.70
  // behind the shock, exact 0.622). vv_catalog.md, "LeBlanc".
  check_leblanc("leblanc", 225, 0.04 * 0.04, {7.719, 8.220}, {4.84e-3, 4.00e-3});
}

TEST_CASE("v0.3 gate: LeBlanc with a refined layer, 225 base", "[app][integration]") {
  // decks/convergence/leblanc_layer_225.json: the 225-cell mesh with
  // [2.96, 3] refined x64 (288 cells; Task 19c). The gate's shock bound is
  // at the 900 base, in scripts/convergence.py; here the measured values.
  // Measured: shock at 8.026 (order 1) and 7.996 (order 2), plateau rho
  // 3.84e-3 and 4.08e-3, L1 7.23e-2 and 1.27e-2; about 9 s and 35 s.
  check_leblanc("convergence/leblanc_layer_225", 288, 0.04 * 0.04, {8.026, 7.996},
                {3.84e-3, 4.08e-3});
}

TEST_CASE("hydro_run: cylindrical Sedov at both orders, 30x30", "[app][integration]") {
  // decks/convergence/sedov_30.json: the quarter plane [0, 1.2]^2 x [0, 0.04],
  // walls everywhere, rho = 1 and P = 1e-6 at rest, 0.246019 per unit length
  // at the origin; tests/oracle_data/sedov.json (ExactPack) has the shock at
  // r = 1, rho = 6 behind it, at t = 1. Order 2 failed at step 85 (negative
  // eps just ahead of the shock) before the SP-V near-rest rule of Task 22b
  // (limiter.hpp; vv_catalog.md, "Sedov"). Measured, shock (the densest
  // cell) / peak rho / radial L1: order 1 0.9677 / 5.007 / 0.1664 (about
  // 7 s), order 2 0.9894 / 5.634 / 0.0753 (about 40 s). Before the mirror
  // images at the walls (Task 49d, limiter.hpp) order 2 had 0.9807 / 5.650 /
  // 0.1101.
  const json oracle = read_oracle("sedov");
  REQUIRE(oracle["t"].get<double>() == 1.0);
  const std::array<double, 2> want_shock = {0.9677, 0.9894};
  const std::array<double, 2> want_peak = {5.007, 5.634};
  const std::array<double, 2> want_l1 = {0.1664, 0.0753};
  std::array<double, 2> l1{};
  for (const int order : {1, 2}) {
    INFO("order " << order);
    json deck = read_deck_json("convergence/sedov_30");
    deck["scheme"] = {{"order", order}};
    const std::string name = "sedov_30_order" + std::to_string(order);
    const auto deck_path = (std::filesystem::temp_directory_path() / (name + ".json")).string();
    {
      std::ofstream out(deck_path);
      out << deck.dump();
    }
    const json dump = run_hydro_deck(deck_path, name);
    std::filesystem::remove(deck_path);
    CHECK(dump["t"].get<double>() == 1.0);
    const auto& cells = dump["cells"];
    const auto x = cells["centroid_x"].get<std::vector<double>>();
    const auto y = cells["centroid_y"].get<std::vector<double>>();
    const auto mass = cells["mass"].get<std::vector<double>>();
    const auto volume = cells["volume"].get<std::vector<double>>();
    const auto rho = cells["density"].get<std::vector<double>>();
    const auto vx = cells["velocity_x"].get<std::vector<double>>();
    const auto vy = cells["velocity_y"].get<std::vector<double>>();
    const auto vz = cells["velocity_z"].get<std::vector<double>>();
    const auto eps = cells["internal_energy"].get<std::vector<double>>();
    const std::size_t n = 30;
    REQUIRE(rho.size() == n * n);
    const double lz = 0.04;

    // Walls do no work: per unit length, mass 1.2^2 and total energy the
    // spike's plus the background's in the other cells, to round-off.
    double m = 0.0, e = 0.0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      m += mass[c];
      e += mass[c] * (eps[c] + 0.5 * (vx[c] * vx[c] + vy[c] * vy[c] + vz[c] * vz[c]));
      CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    }
    CHECK_THAT(m / lz, WithinRel(1.44, 1e-12));
    CHECK_THAT(e / lz, WithinRel(0.246019 + (1.44 - 0.04 * 0.04) * 1e-6 / 0.4, 1e-12));

    // Mirror symmetry about the diagonal: cell (i, j) against (j, i).
    const std::vector<Index> cell = structured_order(deck).cells;
    double mirror = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        mirror = std::max(mirror, std::abs(rho[cell[j * n + i]] - rho[cell[i * n + j]]));
      }
    }
    CHECK(mirror < 1e-10);

    // Shock radius (the densest cell's, as the v0.3 gate), peak density and
    // the radial L1 per unit length; the gas ahead untouched.
    std::size_t densest = 0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      if (rho[c] > rho[densest]) densest = c;
      const double r = std::hypot(x[c], y[c]);
      l1[order - 1] +=
          std::abs(rho[c] - exact_at(oracle, oracle["density"].get<std::vector<double>>(), r)) *
          volume[c] / lz;
      if (r > 1.15) {
        INFO("cell " << c << " at r = " << r);
        CHECK_THAT(rho[c], WithinAbs(1.0, 1e-6));
      }
    }
    const double shock = std::hypot(x[densest], y[densest]);
    INFO("shock at " << shock << ", peak rho " << rho[densest] << ", L1 " << l1[order - 1]);
    CHECK_THAT(shock, WithinAbs(1.0, 0.05));
    CHECK_THAT(shock, WithinAbs(want_shock[order - 1], 0.005));
    CHECK_THAT(rho[densest], WithinRel(want_peak[order - 1], 0.02));
    CHECK_THAT(l1[order - 1], WithinRel(want_l1[order - 1], 0.02));
  }
  CHECK(l1[1] < l1[0]);
}

TEST_CASE("hydro_run: Kidder's shell to tau_1, 10x40", "[app][integration]") {
  // decks/convergence/kidder_10.json: the quarter shell r in [0.9, 1], 10 x
  // 40 cells, gamma = 2, rho 1 to 2 (thesis Eq. 3.10), P = rho^2, at rest,
  // Kidder's pressure law on both surfaces, walls on the planes; compressed
  // to tau_1 = sqrt(3)/2 t_foc, h = 1/2 (decisions.md, "v0.3 test
  // problems"). Order 1, order 2 with SP-V and order 2 unlimited (about 1, 5
  // and 4 s). Measured, L1 / inner and outer radius / max |P / rho^2 - 1|:
  // order 1 6.780e-3 / 0.43938 / 0.49651 / 0.360; SP-V 2.836e-3 / 0.44907 /
  // 0.49913 / 0.0195; unlimited 2.835e-3 / 0.44928 / 0.49923 / 0.017.
  // Order 1 makes entropy in every cell, falling at rate 1 (0.09 at 40). SP-V
  // with the boundary values (Task 23b) keeps the shell isentropic and
  // symmetric except in the inner ring, where the first-order V_p of the
  // pressure boundary lies on the wrong side of V_c; with the previous
  // step's V_p as a control there too (Task 23d) the inner ring is no longer
  // cut, and SP-V is at the unlimited level (entropy 0.0050 at 40, within the
  // gate's 1e-2; vv_catalog.md, "Kidder"). Before Task 23d, 3.408e-3 / 0.1125
  // (0.032 at 40); before Task 23b, SP-V was above order 1 here (1.082e-2,
  // entropy 0.434, mirror 1.5e-3). The MM
  // limiter (Task 23c, removed in Task 24b) was no better: 6.284e-3 /
  // 0.44916 / 0.50063 / 0.132 (vv_catalog.md, "Kidder").
  const hydro::io::Kidder shell{1.0, 2.0, 0.9, 1.0};
  const double gamma = 2.0;
  const double t_focus = hydro::app::kidder_focus_time(shell, gamma);
  const double tau1 = 0.5 * std::sqrt(3.0) * t_focus;
  const double h = hydro::app::kidder_h(tau1, t_focus);
  const json base = read_deck_json("convergence/kidder_10");
  // The deck's constants are the closed form's.
  CHECK_THAT(base["time"]["t_end"].get<double>(), WithinRel(tau1, 1e-15));
  CHECK_THAT(base["boundaries"]["x_min"]["t_focus"].get<double>(), WithinRel(t_focus, 1e-15));
  CHECK(base["boundaries"]["x_min"]["p0"].get<double>() == 1.0);
  CHECK(base["boundaries"]["x_max"]["p0"].get<double>() == 4.0);

  struct Case {
    json scheme;
    double l1, inner, outer, entropy, mirror;
    double eta_min;  // a floor on P / rho^2: order 1 only makes entropy
  };
  const std::array<Case, 3> cases = {{
      {{{"order", 1}}, 6.780e-3, 0.43938, 0.49651, 0.360, 1e-11, 1.0 - 1e-12},
      {{{"order", 2}}, 2.836e-3, 0.44907, 0.49913, 0.0195, 1e-11, 0.98},
      {{{"order", 2}, {"limiter", "none"}}, 2.835e-3, 0.44928, 0.49923, 0.017, 1e-11, 0.98},
  }};
  const std::size_t nr = 10, nt = 40;
  const double lz = 0.01;
  const double mass0 = [&] {
    const HydroState s0 = hydro::app::initial_state(parse_deck(base.dump()));
    double m = 0.0;
    for (const double mc : s0.mass) m += mc;
    return m;
  }();
  std::array<double, 3> l1{};
  for (std::size_t k = 0; k < cases.size(); ++k) {
    const Case& want = cases[k];
    INFO("scheme " << want.scheme.dump());
    json deck = base;
    deck["scheme"] = want.scheme;
    const std::string name = "kidder_10_case" + std::to_string(k);
    const auto deck_path = (std::filesystem::temp_directory_path() / (name + ".json")).string();
    {
      std::ofstream out(deck_path);
      out << deck.dump();
    }
    const json dump = run_hydro_deck(deck_path, name);
    std::filesystem::remove(deck_path);
    CHECK(dump["t"].get<double>() == tau1);
    const auto& cells = dump["cells"];
    const auto x = cells["centroid_x"].get<std::vector<double>>();
    const auto y = cells["centroid_y"].get<std::vector<double>>();
    const auto mass = cells["mass"].get<std::vector<double>>();
    const auto volume = cells["volume"].get<std::vector<double>>();
    const auto rho = cells["density"].get<std::vector<double>>();
    const auto p = cells["pressure"].get<std::vector<double>>();
    const auto vz = cells["velocity_z"].get<std::vector<double>>();
    REQUIRE(rho.size() == nr * nt);

    double m = 0.0, entropy = 0.0, entropy_min = 1.0;
    for (std::size_t c = 0; c < rho.size(); ++c) {
      m += mass[c];
      const double eta = p[c] / std::pow(rho[c], gamma);
      entropy = std::max(entropy, std::abs(eta - 1.0));
      entropy_min = std::min(entropy_min, eta);
      l1[k] += std::abs(rho[c] - hydro::app::kidder_exact_density(shell, gamma, tau1,
                                                                   std::hypot(x[c], y[c]))) *
               volume[c] / lz;
      CHECK_THAT(vz[c], WithinAbs(0.0, 1e-12));
    }
    CHECK_THAT(m, WithinRel(mass0, 1e-14));

    // The shell's surfaces: the mean radius of the nodes at i = 0 and i = nr
    // (structured node i + (nr + 1) (j + (nt + 1) k)), against h 0.9 and h 1.
    const StructuredOrder order = structured_order(deck);
    const auto nx = dump["nodes"]["x"].get<std::vector<double>>();
    const auto ny = dump["nodes"]["y"].get<std::vector<double>>();
    double inner = 0.0, outer = 0.0;
    std::size_t count = 0;
    for (std::size_t q = 0; q < nx.size(); q += nr + 1, ++count) {
      const Index in = order.nodes[q], out = order.nodes[q + nr];
      inner += std::hypot(nx[in], ny[in]);
      outer += std::hypot(nx[out], ny[out]);
    }
    inner /= count;
    outer /= count;

    // Mirror symmetry about theta = 45: cell (i, j) against (i, nt - 1 - j).
    double mirror = 0.0;
    for (std::size_t j = 0; j < nt; ++j) {
      for (std::size_t i = 0; i < nr; ++i) {
        mirror = std::max(mirror, std::abs(rho[order.cells[j * nr + i]] -
                                           rho[order.cells[(nt - 1 - j) * nr + i]]));
      }
    }
    INFO("L1 " << l1[k] << ", radii " << inner << " " << outer << ", entropy " << entropy
         << " (min eta " << entropy_min << "), mirror " << mirror);
    CHECK_THAT(l1[k], WithinRel(want.l1, 0.01));
    CHECK_THAT(inner, WithinAbs(want.inner, 1e-5));
    CHECK_THAT(outer, WithinAbs(want.outer, 1e-5));
    CHECK_THAT(inner, WithinRel(0.9 * h, 0.03));
    CHECK_THAT(outer, WithinRel(h, 0.01));
    CHECK_THAT(entropy, WithinRel(want.entropy, 0.02));
    CHECK(entropy_min > want.eta_min);
    CHECK(mirror < want.mirror);
  }
  CHECK(l1[1] < l1[0]);
  // SP-V at the unlimited level (6e-4 apart, the limiter barely acts).
  CHECK(l1[2] <= l1[1]);
  CHECK_THAT(l1[1], WithinRel(l1[2], 2e-3));
}

TEST_CASE("hydro_run: Kidder 10 on 4 z layers is its slab (v0.5 gate item 1)",
          "[app][integration]") {
  // decks/convergence/kidder_z4_10.json: kidder_10's slab with 4 cells in z,
  // each the slab's thickness (DoD item 2; decisions.md, "v0.5 setups"). A
  // cylindrical flow is z-invariant, so in exact arithmetic the layers are
  // the slab: the same steps, each cell the slab cell of its (x, y), v_z =
  // 0. What the layers add are nodes with no z wall, whose v_z = 0 must come
  // from the nodal solve, and stencils across z. Measured (Task 45), orders
  // 1 and 2: density 8.4e-14 and 1.4e-13 from the slab's, velocity 4.9e-15
  // and 4.1e-14 of the largest speed, |v_z| 1.1e-15 and 3.8e-14 of it. The
  // gate's comparison (10/20/40, and Guderley on 4 layers):
  // scripts/cylindrical_3d.py.
  const hydro::eos::IdealGasEOS eos(2.0);
  for (const int order : {1, 2}) {
    INFO("order " << order);
    std::ostringstream log;
    const auto run = [&](const std::string& name) {
      json deck = read_deck_json(name);
      deck["scheme"] = {{"order", order}};
      deck["output"] = {{"log_every", 0}};
      return hydro::app::run(parse_deck(deck.dump()), log);
    };
    const hydro::app::RunResult slab = run("convergence/kidder_10");
    const hydro::app::RunResult layers = run("convergence/kidder_z4_10");
    CHECK(layers.steps == slab.steps);
    CHECK(layers.t == slab.t);
    const HydroState &a = slab.state, &b = layers.state;
    REQUIRE(b.mesh.num_cells() == 4 * a.mesh.num_cells());
    const auto density = [&](const HydroState& s) {
      return hydro::lagrangian::cell_thermo(s, hydro::lagrangian::cell_face_vectors(s.mesh), eos)
          .density;
    };
    const std::vector<double> rho_a = density(a), rho_b = density(b);
    const std::vector<Vec3> xa = hydro::lagrangian::cell_centers(a.mesh),
                            xb = hydro::lagrangian::cell_centers(b.mesh);
    double speed = 0.0;
    for (Index c = 0; c < a.mesh.num_cells(); ++c) {
      speed = std::max(speed, std::hypot(a.vel_x[c], a.vel_y[c], a.vel_z[c]));
    }
    // Each layer cell against the slab cell nearest it in x-y.
    std::vector<int> layers_of(a.mesh.num_cells(), 0);
    double off = 0.0, drho = 0.0, dv = 0.0, vz = 0.0;
    for (Index c = 0; c < b.mesh.num_cells(); ++c) {
      Index s = 0;
      double best = std::numeric_limits<double>::infinity();
      for (Index q = 0; q < a.mesh.num_cells(); ++q) {
        const double d = std::hypot(xb[c][0] - xa[q][0], xb[c][1] - xa[q][1]);
        if (d < best) {
          best = d;
          s = q;
        }
      }
      ++layers_of[s];
      off = std::max(off, best);
      drho = std::max(drho, std::abs(rho_b[c] - rho_a[s]) / rho_a[s]);
      dv = std::max(dv, std::hypot(b.vel_x[c] - a.vel_x[s], b.vel_y[c] - a.vel_y[s]));
      vz = std::max(vz, std::abs(b.vel_z[c]));
    }
    INFO("centroids " << off << " apart in x-y, density " << drho << ", velocity " << dv / speed
                      << " and |v_z| " << vz / speed << " of the largest speed");
    CHECK(std::all_of(layers_of.begin(), layers_of.end(), [](int n) { return n == 4; }));
    CHECK(off <= 1e-12);
    CHECK(drho <= 1e-11);
    CHECK(dv <= 1e-11 * speed);
    CHECK(vz <= 1e-11 * speed);
  }
}

TEST_CASE("hydro_run: Guderley's converging shock to t = 0.6, 75x20", "[app][integration]") {
  // decks/convergence/guderley_50.json: the quarter disc r in [0, 3], 75 x
  // 20 cells (50 on r in [0, 2]), gamma = 1.4, from the t = 0 profile of
  // tests/oracle_data/guderley.json (ExactPack, rescaled to Caramana-Whalen
  // time: a cold gas at rest inside a converging shock at r = 1), walls on
  // the planes, outflow at r = 3 (decisions.md, "v0.3 test problems"; Task
  // 24). Run to t = 0.6 only, with the deck's dumps up to 0.5 (so the states
  // are the convergence run's): after the collapse at t_c = 0.750024 the
  // axis cells' dt falls to ~4e-6 and the run to 0.9 takes minutes (t = 0.9
  // is convergence.py's). Order 1 and order 2 with SP-V (about 10 and 30 s).
  // Measured: the shock radius (each ray's first crossing of rho = 3.5,
  // linear between centroid radii, mean over the rays) within 0.0065 (order
  // 1) and 0.0075 (order 2) of r_s(t) = (1 - t / t_c)^(1 / lambda) at t =
  // 0.1, ..., 0.6; at 0.6, 0.26167 and 0.25562 (exact 0.26072; the v0.3 gate
  // asks 0.02 at the finest mesh); L1 on r <= 1 at 0.6, 9.633e-2 and
  // 8.511e-2. The rings stay uniform to round-off (2e-12). The two rings that
  // started next to the shock at r = 1 keep a density deficit (7.6 and 6.6
  // against 9.3 and 9.4 at order 1): the start-up error of a sharp shock,
  // as Noh's wall heating, so the density bound skips them.
  const json oracle = read_oracle("guderley");
  const double tc = oracle["t_collapse"].get<double>();
  const double lambda = oracle["lambda"].get<double>();
  const auto shock_exact = [&](double t) { return std::pow(1.0 - t / tc, 1.0 / lambda); };
  json at_06;
  for (const json& p : oracle["profiles"]) {
    if (p["t"].get<double>() == 0.6) at_06 = p;
  }
  REQUIRE(at_06.is_object());
  // The oracle's converging shock is the closed form's.
  CHECK_THAT(at_06["jumps"][0].get<double>(), WithinRel(shock_exact(0.6), 1e-12));
  CHECK_THAT(shock_exact(0.6), WithinAbs(0.2607, 5e-5));
  const auto rho_06 = at_06["density"].get<std::vector<double>>();

  const std::size_t nr = 75, nt = 20;
  const double lz = 0.04;
  const std::array<double, 2> want_shock = {0.26167, 0.25562};
  const std::array<double, 2> want_l1 = {9.633e-2, 8.511e-2};
  const std::array<double, 2> trajectory_tol = {0.0065, 0.0075};
  std::array<double, 2> l1{};
  const auto tmp = std::filesystem::temp_directory_path();
  for (const int order : {1, 2}) {
    INFO("order " << order);
    json deck = read_deck_json("convergence/guderley_50");
    deck["scheme"] = {{"order", order}};
    deck["initial"]["radial_profile"] = std::string(ORACLE_DATA_DIR) + "/guderley.json";
    deck["time"]["t_end"] = 0.6;
    json dumps = json::array();
    std::vector<std::string> paths;
    for (const json& d : deck["output"]["dumps"]) {
      if (d["t"].get<double>() >= 0.6) continue;
      paths.push_back((tmp / ("hydro_test_guderley_o" + std::to_string(order) + "_t" +
                              d["t"].dump() + ".json")).string());
      dumps.push_back({{"t", d["t"]}, {"path", paths.back()}});
    }
    deck["output"]["dumps"] = dumps;
    const std::string name = "guderley_50_order" + std::to_string(order);
    const auto deck_path = (tmp / (name + ".json")).string();
    {
      std::ofstream out(deck_path);
      out << deck.dump();
    }
    for (const std::string& path : paths) std::filesystem::remove(path);
    const json final_dump = run_hydro_deck(deck_path, name);
    std::filesystem::remove(deck_path);
    std::vector<json> states;
    for (const std::string& path : paths) {
      std::ifstream in(path);
      REQUIRE(in);
      states.push_back(json::parse(in));
      std::filesystem::remove(path);
    }
    states.push_back(final_dump);
    REQUIRE(states.size() == 6);

    for (std::size_t k = 0; k < states.size(); ++k) {
      const json& dump = states[k];
      const double t = dump["t"].get<double>();
      INFO("t = " << t);
      CHECK(t == std::array<double, 6>{0.1, 0.2, 0.3, 0.4, 0.5, 0.6}[k]);
      const auto& cells = dump["cells"];
      const auto x = cells["centroid_x"].get<std::vector<double>>();
      const auto y = cells["centroid_y"].get<std::vector<double>>();
      const auto rho = cells["density"].get<std::vector<double>>();
      const auto vz = cells["velocity_z"].get<std::vector<double>>();
      REQUIRE(rho.size() == nr * nt);
      // Each ray's shock: where the density first exceeds 3.5 going out.
      double shock = 0.0, ray_min = 1e300, ray_max = 0.0, ring_spread = 0.0;
      for (std::size_t j = 0; j < nt; ++j) {
        std::size_t i = 0;
        while (rho[j * nr + i] <= 3.5) ++i;
        REQUIRE(i > 0);
        const std::size_t a = j * nr + i - 1, b = j * nr + i;
        const double ra = std::hypot(x[a], y[a]), rb = std::hypot(x[b], y[b]);
        const double s = ra + (3.5 - rho[a]) / (rho[b] - rho[a]) * (rb - ra);
        shock += s / nt;
        ray_min = std::min(ray_min, s);
        ray_max = std::max(ray_max, s);
      }
      for (std::size_t i = 0; i < nr; ++i) {
        double lo = 1e300, hi = 0.0;
        for (std::size_t j = 0; j < nt; ++j) {
          lo = std::min(lo, rho[j * nr + i]);
          hi = std::max(hi, rho[j * nr + i]);
        }
        ring_spread = std::max(ring_spread, hi - lo);
      }
      for (const double v : vz) CHECK_THAT(v, WithinAbs(0.0, 1e-12));
      INFO("shock " << shock << " (exact " << shock_exact(t) << "), rays " << ray_max - ray_min
                    << " apart, rings " << ring_spread);
      CHECK_THAT(shock, WithinAbs(shock_exact(t), trajectory_tol[order - 1]));
      CHECK(ray_max - ray_min < 1e-12);
      CHECK(ring_spread < 1e-10);
      if (k + 1 < states.size()) continue;

      // t = 0.6: the shock, the L1 on r <= 1, the density behind the shock
      // on r in [0.45, 1] (past the start-up rings) within 2% of exact.
      CHECK_THAT(shock, WithinAbs(0.2607, 0.02));
      CHECK_THAT(shock, WithinAbs(want_shock[order - 1], 5e-4));
      const auto volume = cells["volume"].get<std::vector<double>>();
      double behind = 0.0;
      for (std::size_t c = 0; c < rho.size(); ++c) {
        const double r = std::hypot(x[c], y[c]);
        if (r > 1.0) continue;
        const double exact = exact_at(at_06, rho_06, r);
        l1[order - 1] += std::abs(rho[c] - exact) * volume[c] / lz;
        if (r >= 0.45) behind = std::max(behind, std::abs(rho[c] / exact - 1.0));
      }
      INFO("L1 " << l1[order - 1] << ", behind the shock within " << behind);
      CHECK_THAT(l1[order - 1], WithinRel(want_l1[order - 1], 0.01));
      CHECK(behind < 0.02);
    }
  }
  CHECK(l1[1] < l1[0]);
}

namespace {

// Pressure errors of a Taylor-Green run against the exact (initial)
// pressure at each cell's centroid, thesis Eq. 3.7: L1, L2, Linf.
std::array<double, 3> taylor_green_errors(const Deck& deck, const HydroState& s) {
  using namespace hydro::lagrangian;
  const auto faces = cell_face_vectors(s.mesh);
  const CellThermo thermo = cell_thermo(s, faces, hydro::eos::IdealGasEOS(deck.gamma));
  const auto centers = cell_centers(s.mesh);
  double volume = 0.0, l1 = 0.0, l2 = 0.0, linf = 0.0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    const double v = cell_volume(s.mesh, c, faces);
    const double dp = std::abs(thermo.pressure[c] -
                               hydro::app::taylor_green_pressure(*deck.taylor_green, centers[c]));
    volume += v;
    l1 += v * dp;
    l2 += v * dp * dp;
    linf = std::max(linf, dp);
  }
  return {l1 / volume, std::sqrt(l2 / volume), linf};
}

}  // namespace

TEST_CASE("hydro_run: Taylor-Green vortex converges at order ~2", "[app][integration]") {
  // decks/taylor_green.json (thesis Sec. 3.2) at 10x10, 20x20 and 40x40, to
  // t = 0.5. The thesis's Table 3.1(b) (predictor-corrector, Green
  // gradients, unlimited), L1 / L2 pressure errors: 3.72e-2 / 4.96e-2,
  // 2.11e-2 / 2.37e-2 (its "2.11e-3" is a typo: the order it gives, 0.82,
  // needs 2.11e-2), 8.29e-3 / 9.61e-3, then 2.39e-3 / 2.83e-3 at 80x80.
  // Measured at order 2: 2.81e-2 / 3.98e-2, 2.03e-2 / 2.28e-2, 8.08e-3 /
  // 9.44e-3 (2.31e-3 / 2.76e-3 at 80x80, L1 order 1.81 vs the thesis's
  // 1.79; 160x160 and up via scripts/taylor_green_convergence.py). At order
  // 1: L1 1.37e-1, 9.09e-2, 5.29e-2 (orders 0.59, 0.78; 0.89 at 80x80).
  // About 20 s at order 2, 6 s at order 1, optimized.
  const json base = read_deck_json("taylor_green");
  const std::array<int, 3> sizes = {10, 20, 40};
  std::array<std::array<std::array<double, 3>, 3>, 2> errors{};  // [order][mesh][norm]
  for (const int order : {1, 2}) {
    for (std::size_t m = 0; m < sizes.size(); ++m) {
      json j = base;
      j["mesh"]["cells"] = {sizes[m], sizes[m], 1};
      j["scheme"]["order"] = order;
      const Deck deck = parse_deck(j.dump());
      std::ostringstream log;
      const auto r = hydro::app::run(deck, log);
      CHECK(r.t == 0.5);
      errors[order - 1][m] = taylor_green_errors(deck, r.state);
    }
  }
  auto rate = [&](int order, std::size_t m, int norm) {
    return std::log2(errors[order - 1][m - 1][norm] / errors[order - 1][m][norm]);
  };
  for (int norm = 0; norm < 3; ++norm) {
    INFO("norm " << norm << ": order 2 errors " << errors[1][0][norm] << ", "
         << errors[1][1][norm] << ", " << errors[1][2][norm] << "; order 1 "
         << errors[0][0][norm] << ", " << errors[0][1][norm] << ", " << errors[0][2][norm]);
    for (std::size_t m = 0; m < sizes.size(); ++m) {
      CHECK(errors[1][m][norm] < errors[0][m][norm]);
      if (m > 0) {
        CHECK(errors[1][m][norm] < errors[1][m - 1][norm]);
        CHECK(errors[0][m][norm] < errors[0][m - 1][norm]);
      }
    }
  }
  // L1 and L2: the order-2 rate rises towards 2 and passes the order-1 one;
  // within a factor 1.5 of the thesis's errors.
  for (int norm = 0; norm < 2; ++norm) {
    INFO("norm " << norm << ": order 2 rates " << rate(2, 1, norm) << ", "
         << rate(2, 2, norm) << "; order 1 " << rate(1, 1, norm) << ", " << rate(1, 2, norm));
    CHECK(rate(2, 2, norm) > rate(2, 1, norm));
    CHECK(rate(2, 2, norm) > 1.2);
    CHECK(rate(2, 2, norm) > rate(1, 2, norm) + 0.3);
    CHECK(rate(1, 2, norm) > 0.6);
    CHECK(rate(1, 2, norm) < 1.2);
  }
  const std::array<std::array<double, 3>, 2> thesis = {{{3.72e-2, 2.11e-2, 8.29e-3},
                                                         {4.96e-2, 2.37e-2, 9.61e-3}}};
  for (int norm = 0; norm < 2; ++norm) {
    for (std::size_t m = 0; m < sizes.size(); ++m) {
      INFO("norm " << norm << ", " << sizes[m] << "x" << sizes[m]);
      CHECK(errors[1][m][norm] < 1.5 * thesis[norm][m]);
      CHECK(errors[1][m][norm] > thesis[norm][m] / 1.5);
    }
  }
}

namespace {

// L1 density errors of decks/convergence/<problem>_<n>.json at each n, run
// in-process at the given order; area(n) is the deck's y-z cross-section.
template <typename Area>
std::vector<double> family_errors(const std::string& problem, const std::vector<int>& sizes,
                                  int order, Area area) {
  const json oracle = read_oracle(problem);
  std::vector<double> errors;
  for (const int n : sizes) {
    std::ifstream in(std::string(DECK_DIR) + "/convergence/" + problem + "_" +
                     std::to_string(n) + ".json");
    REQUIRE(in);
    json j = json::parse(in);
    j["scheme"]["order"] = order;
    std::ostringstream log;
    const auto r = hydro::app::run(parse_deck(j.dump()), log);
    // The dump's fields, as l1_density_error reads them.
    const auto faces = hydro::lagrangian::cell_face_vectors(r.state.mesh);
    const auto centers = hydro::lagrangian::cell_centers(r.state.mesh);
    json dump;
    std::vector<double> x, volume, rho;
    for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
      x.push_back(centers[c][0]);
      volume.push_back(hydro::lagrangian::cell_volume(r.state.mesh, c, faces));
      rho.push_back(r.state.mass[c] / volume.back());
    }
    dump["cells"] = {{"centroid_x", x}, {"volume", volume}, {"density", rho}};
    errors.push_back(l1_density_error(dump, oracle, area(n)));
  }
  return errors;
}

double rate(const std::vector<double>& e, const std::vector<int>& n, std::size_t i) {
  return std::log(e[i - 1] / e[i]) / std::log(static_cast<double>(n[i]) / n[i - 1]);
}

// The v0.2 gate (roadmap.md) on one family: errors fall with resolution at
// both orders, and order 2's are below order 1's at every resolution.
void check_gate(const std::vector<double>& first, const std::vector<double>& second) {
  for (std::size_t i = 0; i < first.size(); ++i) {
    INFO("resolution " << i << ": order 1 " << first[i] << ", order 2 " << second[i]);
    CHECK(second[i] < first[i]);
    if (i > 0) {
      CHECK(first[i] < first[i - 1]);
      CHECK(second[i] < second[i - 1]);
    }
  }
}

}  // namespace

TEST_CASE("v0.2 gate: Sod at 50, 100, 200 cells", "[app][integration]") {
  // decks/convergence/sod_<n>.json (cubic cells, n x 2 x 2). L1 density
  // error against the oracle (interpolated, so slightly above
  // scripts/convergence.py's exact-solution numbers): measured with the
  // script, order 1 2.81e-2, 1.91e-2, 1.24e-2 (rates 0.56, 0.63, the
  // contact's ~h^(1/2)); order 2 1.24e-2, 6.85e-3, 3.53e-3 (0.86, 0.96).
  const std::vector<int> n = {50, 100, 200};
  auto area = [](int cells) { return (2.0 / cells) * (2.0 / cells); };
  const auto first = family_errors("sod", n, 1, area);
  const auto second = family_errors("sod", n, 2, area);
  check_gate(first, second);
  INFO("rates order 1 " << rate(first, n, 1) << ", " << rate(first, n, 2) << "; order 2 "
       << rate(second, n, 1) << ", " << rate(second, n, 2));
  CHECK(rate(first, n, 2) > 0.5);
  CHECK(rate(second, n, 2) > 0.8);
  CHECK(second[2] < 0.4 * first[2]);
}

TEST_CASE("v0.2 gate: planar Noh at 50, 100, 200 cells", "[app][integration]") {
  // decks/convergence/noh_<n>.json. Measured (exact solution): order 1
  // 3.90e-2, 1.94e-2, 9.62e-3; order 2 3.10e-2, 1.56e-2, 7.91e-3; rates
  // 1.0 at both orders (a shock: second order shows in the constant).
  const std::vector<int> n = {50, 100, 200};
  auto area = [](int cells) { return (1.0 / cells) * (1.0 / cells); };
  const auto first = family_errors("noh", n, 1, area);
  const auto second = family_errors("noh", n, 2, area);
  check_gate(first, second);
  for (std::size_t i = 1; i < n.size(); ++i) {
    CHECK_THAT(rate(first, n, i), WithinAbs(1.0, 0.1));
    CHECK_THAT(rate(second, n, i), WithinAbs(1.0, 0.1));
  }
}

TEST_CASE("v0.2 gate: Saltzman at 50x5 cells", "[app][integration]") {
  // decks/convergence/saltzman_50.json at both orders, the cheapest member
  // (100x10 and 200x20 at order 2 take 1 and 8 min; they are in
  // scripts/convergence.py). Measured: order 1 9.09e-2, order 2 7.03e-2.
  // Order 2 at 100x10 failed at step 537 before Task 15 (round-off negative
  // eps in cold gas, see cell_thermo).
  const std::vector<int> n = {50};
  auto area = [](int cells) { return 0.1 * (1.0 / cells); };
  const auto first = family_errors("saltzman", n, 1, area);
  const auto second = family_errors("saltzman", n, 2, area);
  check_gate(first, second);
}

namespace {

// Task 34, the bit-identity rule across the switch (decisions.md,
// "Ordering", rule 1): a v0.3 deck on the uniform forest against the same
// deck on the structured mesh, at orders 1 and 2 (order 2 as the deck has it:
// SP-V, or Taylor-Green's unlimited). The same steps to the same t_end, and
// the cells, matched by centroid on the initial meshes, agree in density to
// bound[order - 1], relative: 1e-10 unless a larger difference has been
// traced to a discrete switch. Measured, the largest relative density
// difference per deck at orders 1 / 2: Sod 8e-14 / 1e-13, Noh 1.2e-9 /
// 9e-14, Saltzman 5e-13 / 6e-13, Kidder 10 1e-13 / 2e-13, Taylor-Green 1e-14
// / 1e-14, Sedov 30 4e-14 / 3e-14, LeBlanc layer 225 2e-12 / 2e-11.
void check_producers_match(const std::string& name, std::array<double, 2> bound = {1e-10,
                                                                                   1e-10}) {
  for (const int order : {1, 2}) {
    INFO(name << ", order " << order);
    json deck = read_deck_json(name);
    if (order == 1) {
      deck["scheme"] = {{"order", 1}};
    } else {
      deck["scheme"]["order"] = 2;
    }
    deck["output"] = {{"log_every", 0}};
    deck["mesh"]["producer"] = "structured";
    const Deck structured = parse_deck(deck.dump());
    deck["mesh"]["producer"] = "forest";
    const Deck forest = parse_deck(deck.dump());
    std::ostringstream log;
    const hydro::app::RunResult a = hydro::app::run(structured, log);
    const hydro::app::RunResult b = hydro::app::run(forest, log);
    CHECK(a.steps == b.steps);
    CHECK(a.t == b.t);
    const std::vector<Index> match =
        match_cells(hydro::app::initial_mesh(structured), hydro::app::initial_mesh(forest));
    const hydro::eos::IdealGasEOS eos(structured.gamma);
    const auto density = [&](const HydroState& s) {
      return hydro::lagrangian::cell_thermo(s, hydro::lagrangian::cell_face_vectors(s.mesh), eos)
          .density;
    };
    const std::vector<double> rho_a = density(a.state), rho_b = density(b.state);
    double worst = 0.0;
    Index worst_cell = 0;
    for (Index c = 0; c < a.state.mesh.num_cells(); ++c) {
      const double diff = std::abs(rho_a[c] - rho_b[match[c]]) / rho_a[c];
      if (diff > worst) {
        worst = diff;
        worst_cell = c;
      }
    }
    INFO("largest relative density difference " << worst << ", structured cell " << worst_cell);
    CHECK(worst <= bound[order - 1]);
  }
}

}  // namespace

TEST_CASE("producers: Sod on the forest matches the structured mesh", "[app][integration]") {
  check_producers_match("sod");
}

TEST_CASE("producers: Noh on the forest matches the structured mesh", "[app][integration]") {
  // Order 1: 1.2e-9, traced (hydro_run --probe, Task 34) to a discrete
  // switch. In the cold gas ahead of the shock, eps = E - |V|^2/2 is a
  // round-off of 0.5 - 0.5: at step 300 it is +5.6e-17 in structured cell 23
  // and -5.6e-17 in the forest's, so cell_thermo keeps a sound speed of
  // 7.9e-9 in one and clamps it to 0 in the other. With it, node x = 0.24
  // takes a 2.5e-9 velocity precursor in one run only, carried to the end.
  check_producers_match("noh", {1e-8, 1e-10});
}

TEST_CASE("producers: Saltzman on the forest matches the structured mesh",
          "[app][integration]") {
  check_producers_match("saltzman");
}

TEST_CASE("producers: Kidder 10 on the forest matches the structured mesh",
          "[app][integration]") {
  check_producers_match("convergence/kidder_10");
}

TEST_CASE("producers: Taylor-Green on the forest matches the structured mesh",
          "[app][integration]") {
  check_producers_match("taylor_green");
}

TEST_CASE("producers: Sedov 30 on the forest matches the structured mesh",
          "[app][integration]") {
  check_producers_match("convergence/sedov_30");
}

TEST_CASE("producers: LeBlanc layer 225 on the forest matches the structured mesh",
          "[app][integration]") {
  check_producers_match("convergence/leblanc_layer_225");
}

TEST_CASE("parse_deck: mesh.refine, forest only", "[io]") {
  json j = small_deck();
  j["mesh"]["producer"] = "forest";
  j["mesh"]["refine"] = {{{"min", {0.0, 0.0, 0.0}}, {"max", {0.25, 0.25, 0.25}}, {"level", 2}},
                         {{"min", {0.5, 0.0, 0.0}}, {"max", {1.0, 1.0, 1.0}}, {"level", 1}}};
  const Deck d = parse_deck(j.dump());
  REQUIRE(d.refine.size() == 2);
  CHECK(d.refine[0].min == Vec3{0.0, 0.0, 0.0});
  CHECK(d.refine[0].max == Vec3{0.25, 0.25, 0.25});
  CHECK(d.refine[0].level == 2);
  CHECK(d.refine[1].level == 1);
  CHECK(parse_deck(small_deck().dump()).refine.empty());

  auto rejected = [&](const json& refine, const std::string& message) {
    json bad = j;
    bad["mesh"]["refine"] = refine;
    check_rejected(bad, message);
  };
  rejected(json::array(), "mesh.refine: expected a non-empty array");
  rejected({{{"min", {0, 0, 0}}, {"max", {1, 1, 1}}, {"level", 0}}}, "refine[0].level: must be in");
  rejected({{{"min", {0, 0, 0}}, {"max", {1, 1, 1}}, {"level", 19}}}, "refine[0].level: must be in");
  rejected({{{"min", {0, 0, 0}}, {"max", {1, 0, 1}}, {"level", 1}}}, "refine[0].max: must exceed min");
  rejected({{{"min", {0, 0, 0}}, {"max", {1, 1, 1}}}}, "level");
  rejected({{{"min", {0, 0, 0}}, {"max", {1, 1, 1}}, {"level", 1}, {"lvl", 1}}}, "lvl");
  json structured = j;
  structured["mesh"].erase("producer");
  check_rejected(structured, "mesh.refine: needs mesh.producer \"forest\"");
}

TEST_CASE("initial_mesh: mesh.refine refines the forest, then balances it", "[app]") {
  // small_deck's 4 x 1 x 1 cubes of edge 0.25: the leaves with centers in
  // the first cube go to level 2 (64 cells), balance takes the second cube
  // to level 1 (8), the other two stay: 74 cells, the box's volume.
  json j = small_deck();
  j["mesh"]["producer"] = "forest";
  j["mesh"]["refine"] = {{{"min", {0.0, 0.0, 0.0}}, {"max", {0.25, 0.25, 0.25}}, {"level", 2}}};
  const HydroState s = hydro::app::initial_state(parse_deck(j.dump()));
  REQUIRE(s.mesh.num_cells() == 74);
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  double volume = 0.0, mass = 0.0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    volume += hydro::lagrangian::cell_volume(s.mesh, c, faces);
    mass += s.mass[c];
  }
  CHECK_THAT(volume, WithinRel(0.0625, 1e-14));
  // Regions by centroid: x < 0.5 is the left state, the first two cubes.
  CHECK_THAT(mass, WithinRel(0.5 * 0.0625 * (1.0 + 0.125), 1e-14));
}

namespace {

// The densities, x velocities and transverse speeds of a slab run, by
// column: the cells sorted by centroid x into columns of equal x (to 1e-9
// of the box), each column's values. Every column's cells must agree.
struct Columns {
  std::vector<double> x, density, velocity_x;
  double transverse = 0.0;      // largest |v_y|, |v_z|
  double spread = 0.0;          // largest relative density spread in a column
};
Columns slab_columns(const HydroState& s) {
  const hydro::eos::IdealGasEOS eos(1.4);
  const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
  const auto thermo = hydro::lagrangian::cell_thermo(s, faces, eos);
  const auto xc = hydro::lagrangian::cell_centers(s.mesh);
  std::vector<Index> order(s.mesh.num_cells());
  for (Index c = 0; c < s.mesh.num_cells(); ++c) order[c] = c;
  std::sort(order.begin(), order.end(), [&](Index a, Index b) { return xc[a][0] < xc[b][0]; });
  Columns cols;
  for (std::size_t n = 0; n < order.size(); ++n) {
    const Index c = order[n];
    cols.transverse = std::max({cols.transverse, std::abs(s.vel_y[c]), std::abs(s.vel_z[c])});
    if (n == 0 || xc[c][0] - cols.x.back() > 1e-9) {
      cols.x.push_back(xc[c][0]);
      cols.density.push_back(thermo.density[c]);
      cols.velocity_x.push_back(s.vel_x[c]);
      continue;
    }
    cols.spread = std::max(cols.spread,
                           std::abs(thermo.density[c] - cols.density.back()) / cols.density.back());
  }
  return cols;
}

}  // namespace

TEST_CASE("hydro_run: Sod on an uneven forest (paper Sec. 6.1)", "[app][integration]") {
  // decks/sod_uneven.json: decks/sod.json's 100 x 2 x 2 forest with x >= 0.6
  // refined once (200 x 4 x 4 there), so the shock crosses a 2x jump in
  // resolution through hanging nodes. Its twin without hanging nodes is the
  // same jump in x alone, x_segments of 60 then 80 cells on a 2 x 2
  // cross-section: the same cell lengths and lambda_c, so the same dt. A 1D
  // flow cannot tell them apart, except through x_c at order 2 (the coarse
  // cell next to the jump has 5 hanging nodes on its +x side, which pull its
  // node average 0.19 of its length towards them). Order 1: equal to
  // round-off, measured 3e-13 in density, 361 steps each. Order 2: both 1D,
  // the jump cell's density 1.2% apart (decisions.md, "The forest behind
  // Mesh"; NOTES.md, "Task 35"). The jump's own effect, Noh's type #2 error
  // (Fig. 17's up-shoot at x = 0.74, where the material from x = 0.6 is at t
  // = 0.2), is reported there, not gated.
  std::ostringstream log;
  json uneven = read_deck_json("sod_uneven");
  json graded = read_deck_json("sod");
  graded["mesh"]["cells"] = {140, 2, 2};
  graded["mesh"]["x_segments"] = {{0.0, 0.6, 60}, {0.6, 1.0, 80}};
  for (const int order : {1, 2}) {
    INFO("order " << order);
    uneven["scheme"] = {{"order", order}};
    graded["scheme"] = {{"order", order}};
    const auto a = hydro::app::run(parse_deck(uneven.dump()), log);
    const auto b = hydro::app::run(parse_deck(graded.dump()), log);
    CHECK(a.state.mesh.num_cells() == 60 * 4 + 40 * 32);
    const Columns ca = slab_columns(a.state), cb = slab_columns(b.state);
    REQUIRE(ca.x.size() == 140);
    REQUIRE(cb.x.size() == 140);
    CHECK(ca.transverse < 1e-12);
    CHECK(cb.transverse < 1e-12);
    CHECK(ca.spread < 1e-12);
    if (order == 2) continue;
    CHECK(a.steps == b.steps);
    double worst = 0.0;
    for (std::size_t i = 0; i < 140; ++i) {
      worst = std::max(worst, std::abs(ca.density[i] - cb.density[i]) / cb.density[i]);
      CHECK_THAT(ca.velocity_x[i], WithinAbs(cb.velocity_x[i], 1e-10));
    }
    INFO("largest relative density difference " << worst);
    CHECK(worst < 1e-10);
  }
}

TEST_CASE("hydro_run: Sod in Euler mode against the Lagrangian run (paper Fig. 19)",
          "[app][integration]") {
  // Task 36: decks/sod.json (100 x 2 x 2) at order-2 hydro, in Lagrange mode
  // and in indirect Euler mode (a Lagrangian step, then the swept-face remap
  // back to the initial mesh) with first- and second-order remap. The Euler
  // runs stay on the initial mesh bit for bit, keep the flow 1D (the walls'
  // ghost cells in the remap's gradients), and conserve mass and energy:
  // nothing crosses the outflow ends, at rest by t = 0.2. The paper's
  // ordering (Fig. 19): first-order remap far more diffusive, second-order
  // close to but above the Lagrangian run. Measured: L1 6.85e-3 (Lagrange,
  // 212 steps), 1.546e-2 (remap order 1, 101 steps), 7.25e-3 (order 2, 108
  // steps; 7.26e-3 before Task 42's FCR); the 200 x 4 x 4 runs are in
  // vv_catalog.md, "Sod in Euler mode".
  std::ostringstream log;
  json deck = read_deck_json("sod");
  deck["scheme"] = {{"order", 2}};
  const json oracle = read_oracle("sod");
  const auto rho_ex = oracle["density"].get<std::vector<double>>();
  const auto l1 = [&](const Columns& cols) {
    double sum = 0.0;  // per unit cross-section: each column's length 0.01
    for (std::size_t i = 0; i < cols.x.size(); ++i) {
      sum += std::abs(cols.density[i] - exact_at(oracle, rho_ex, cols.x[i])) * 0.01;
    }
    return sum;
  };
  const auto lagrange = hydro::app::run(parse_deck(deck.dump()), log);
  const double l1_lagrange = l1(slab_columns(lagrange.state));
  const hydro::mesh::Mesh initial = hydro::app::initial_mesh(parse_deck(deck.dump()));
  const HydroState start = hydro::app::initial_state(parse_deck(deck.dump()));
  double l1_euler[2];
  for (const int order : {1, 2}) {
    INFO("remap order " << order);
    deck["ale"] = {{"mode", "euler"}, {"remap_order", order}};
    const auto r = hydro::app::run(parse_deck(deck.dump()), log);
    CHECK(r.t == 0.2);
    CHECK(r.remap_substeps >= r.steps);
    CHECK(r.state.mesh.node_x == initial.node_x);
    CHECK(r.state.mesh.node_y == initial.node_y);
    CHECK(r.state.mesh.node_z == initial.node_z);
    const Columns cols = slab_columns(r.state);
    REQUIRE(cols.x.size() == 100);
    CHECK(cols.transverse < 1e-12);
    CHECK(cols.spread < 1e-12);
    double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
    for (Index c = 0; c < start.mesh.num_cells(); ++c) {
      m0 += start.mass[c];
      e0 += start.mass[c] * start.total_energy[c];
      m1 += r.state.mass[c];
      e1 += r.state.mass[c] * r.state.total_energy[c];
    }
    CHECK_THAT(m1, WithinRel(m0, 1e-13));
    CHECK_THAT(e1, WithinRel(e0, 1e-12));
    l1_euler[order - 1] = l1(cols);
  }
  INFO("L1: Lagrange " << l1_lagrange << ", Euler remap order 1 " << l1_euler[0]
                       << ", order 2 " << l1_euler[1]);
  CHECK(l1_lagrange < l1_euler[1]);
  CHECK(l1_euler[1] < 0.5 * l1_euler[0]);
  CHECK(l1_euler[1] < 0.0076);
  CHECK(l1_euler[0] < 0.016);
}

TEST_CASE("hydro_run: Sod-AMR by Ao2 against the uniform finest mesh", "[app][integration]") {
  // Task 38: the gate's Sod-AMR (decks/amr/sod_amr.json: Ao2 at T = 0.02,
  // eps_T = 1/5, a 1-cell buffer, stride 10, lmax 2) at half its base, 25 x
  // 1 x 1 cubic cells on [0, 1] x [0, 0.04]^2, against the uniform 100 x 4 x 4
  // at order 2, with the gate's bounds: L1 at most 1.2x the uniform run's,
  // at most 50% of its cells after every regrid, conservation to 1e-12.
  // Measured: L1 7.13e-3 against 7.16e-3 (1.00x), at most 620 of 1600 cells.
  json amr = read_deck_json("amr/sod_amr");
  amr["mesh"]["cells"] = {25, 1, 1};
  amr["mesh"]["max"] = {1.0, 0.04, 0.04};
  for (json& r : amr["initial"]["regions"]) r["max"] = {0.5, 0.04, 0.04};
  amr["output"] = {{"log_every", 0}};
  json uniform = amr;
  uniform.erase("amr");
  uniform["mesh"]["cells"] = {100, 4, 4};
  const json oracle = read_oracle("sod");
  const auto rho_ex = oracle["density"].get<std::vector<double>>();
  const auto l1 = [&](const HydroState& s) {
    const Columns cols = slab_columns(s);
    CHECK(cols.transverse < 1e-12);
    CHECK(cols.spread < 1e-12);
    const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
    const auto thermo = hydro::lagrangian::cell_thermo(s, faces, hydro::eos::IdealGasEOS(1.4));
    const auto xc = hydro::lagrangian::cell_centers(s.mesh);
    double e = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      e += std::abs(thermo.density[c] - exact_at(oracle, rho_ex, xc[c][0])) *
           hydro::lagrangian::cell_volume(s.mesh, c, faces) / (0.04 * 0.04);
    }
    return e;
  };
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(amr.dump()), log);
  const auto u = hydro::app::run(parse_deck(uniform.dump()), log);
  const double l1_amr = l1(r.state), l1_uniform = l1(u.state);
  INFO("L1 AMR " << l1_amr << ", uniform " << l1_uniform << "; at most " << r.amr_max_cells
                 << " cells");
  CHECK(r.regrids > 10);
  CHECK(r.amr_refused == 0);
  CHECK(r.amr_conservation < 1e-12);
  CHECK(r.amr_volume_change < 1e-12);
  CHECK(r.amr_max_cells <= 800);
  CHECK(l1_amr <= 1.2 * l1_uniform);

  // The initial adaptation: at t = 0 the cells at the contact reach level 2
  // (1/4 of the base cell), those far from it stay at level 0 (volumes to
  // 1e-3: one step of 1e-6 has moved the nodes).
  amr["time"]["t_end"] = 1e-6;
  const auto start = hydro::app::run(parse_deck(amr.dump()), log);
  const auto faces = hydro::lagrangian::cell_face_vectors(start.state.mesh);
  const auto xc = hydro::lagrangian::cell_centers(start.state.mesh);
  for (Index c = 0; c < start.state.mesh.num_cells(); ++c) {
    const double v = hydro::lagrangian::cell_volume(start.state.mesh, c, faces);
    INFO("cell at x = " << xc[c][0]);
    if (std::abs(xc[c][0] - 0.5) < 0.01) CHECK_THAT(v, WithinRel(std::pow(0.01, 3), 1e-3));
    if (std::abs(xc[c][0] - 0.5) > 0.2) CHECK_THAT(v, WithinRel(std::pow(0.04, 3), 1e-3));
  }
}

TEST_CASE("hydro_run: Sod Euler-AMR by Ao2 against the uniform Euler finest mesh",
          "[app][integration]") {
  // Task 39: the half-size Sod-AMR above (base 25 x 1 x 1, Ao2 at T = 0.02,
  // lmax 2) in indirect Euler mode, second-order remap, against the uniform
  // 100 x 4 x 4 Euler run, with the gate's bounds: L1 at most 1.2x, at most
  // 50% of its cells after every regrid. Walls at both ends (no wave reaches
  // them by t = 0.2), so the whole run conserves mass and total energy (its
  // exact initial values: the initial adaptation samples the deck's state on
  // the refined mesh). After every regrid the step remaps back to the
  // regridded mesh: the mesh stays the forest's, every node on the finest
  // lattice (spacing 0.01). Both runs stay 1D to round-off (gate item 6,
  // Task 40b; before it the AMR run's z layers parted by 1.8e-5 in density).
  json amr = read_deck_json("amr/sod_amr");
  amr["mesh"]["cells"] = {25, 1, 1};
  amr["mesh"]["max"] = {1.0, 0.04, 0.04};
  for (json& r : amr["initial"]["regions"]) r["max"] = {0.5, 0.04, 0.04};
  amr["boundaries"]["x_min"] = "symmetry";
  amr["boundaries"]["x_max"] = "symmetry";
  amr["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
  amr["output"] = {{"log_every", 0}};
  json uniform = amr;
  uniform.erase("amr");
  uniform["mesh"]["cells"] = {100, 4, 4};
  const json oracle = read_oracle("sod");
  const auto rho_ex = oracle["density"].get<std::vector<double>>();
  const auto l1 = [&](const HydroState& s, double one_d) {
    const Columns cols = slab_columns(s);
    INFO("transverse velocity " << cols.transverse << ", z-layer spread " << cols.spread);
    CHECK(cols.transverse < one_d);
    CHECK(cols.spread < one_d);
    const auto faces = hydro::lagrangian::cell_face_vectors(s.mesh);
    const auto thermo = hydro::lagrangian::cell_thermo(s, faces, hydro::eos::IdealGasEOS(1.4));
    const auto xc = hydro::lagrangian::cell_centers(s.mesh);
    double e = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      e += std::abs(thermo.density[c] - exact_at(oracle, rho_ex, xc[c][0])) *
           hydro::lagrangian::cell_volume(s.mesh, c, faces) / (0.04 * 0.04);
    }
    return e;
  };
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(amr.dump()), log);
  const auto u = hydro::app::run(parse_deck(uniform.dump()), log);
  const double l1_amr = l1(r.state, 1e-11), l1_uniform = l1(u.state, 1e-12);
  INFO("L1 Euler-AMR " << l1_amr << ", uniform Euler " << l1_uniform << "; at most "
                       << r.amr_max_cells << " cells");
  CHECK(r.regrids >= 10);
  CHECK(r.amr_refused == 0);
  CHECK(r.amr_conservation < 1e-12);
  CHECK(r.amr_volume_change < 1e-12);
  CHECK(r.amr_max_cells <= 800);
  CHECK(l1_amr <= 1.2 * l1_uniform);
  double m1 = 0.0, e1 = 0.0;
  for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
    m1 += r.state.mass[c];
    e1 += r.state.mass[c] * r.state.total_energy[c];
  }
  const double half = 0.5 * 0.04 * 0.04;  // the volume of each side
  CHECK_THAT(m1, WithinRel((1.0 + 0.125) * half, 1e-13));
  CHECK_THAT(e1, WithinRel((1.0 + 0.1) / 0.4 * half, 1e-13));
  const hydro::mesh::Mesh& m = r.state.mesh;
  double off = 0.0;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    for (const double x : {m.node_x[p], m.node_y[p], m.node_z[p]}) {
      off = std::max(off, std::abs(x / 0.01 - std::round(x / 0.01)));
    }
  }
  CHECK(off < 1e-12);
}

TEST_CASE("hydro_run: Sod-AMR's slab stays 1D in Lagrange and Euler mode (gate item 6)",
          "[app][integration]") {
  // Task 40b: the half-size Sod-AMR above with Adiff at T = 0.05, as the
  // gate's Adiff runs, walls at both ends; its regrids refine cells next to
  // coarser ones where the profile is curved. The remap's least squares gave
  // such a cell a gradient across the slab (its coarser neighbor's centroid
  // off its axes), so its children parted the slab's layers, and the next
  // hydro step turned that into transverse velocity: |v_z| 5.2e-6 of the
  // largest speed in Lagrange mode, z layers 2.4e-5 apart in density in
  // Euler mode. The fit leaves the coarser cells out
  // (remap::least_squares_gradients) and item 6's bounds hold: |v_y|, |v_z|
  // at most 1e-11 of the largest speed, the densities of each x column
  // (all its layers) within 1e-11. Measured: 3.4e-15 and 4.3e-14 (Lagrange),
  // 1.7e-15 and 1.5e-13 (Euler).
  json deck = read_deck_json("amr/sod_amr");
  deck["mesh"]["cells"] = {25, 1, 1};
  deck["mesh"]["max"] = {1.0, 0.04, 0.04};
  for (json& r : deck["initial"]["regions"]) r["max"] = {0.5, 0.04, 0.04};
  deck["boundaries"]["x_min"] = "symmetry";
  deck["boundaries"]["x_max"] = "symmetry";
  deck["amr"]["criterion"]["type"] = "adiff";
  deck["amr"]["criterion"]["threshold"] = 0.05;
  deck["output"] = {{"log_every", 0}};
  for (const bool euler : {false, true}) {
    json d = deck;
    if (euler) d["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    std::ostringstream log;
    const auto r = hydro::app::run(parse_deck(d.dump()), log);
    const HydroState& s = r.state;
    double speed = 0.0;
    for (Index c = 0; c < s.mesh.num_cells(); ++c) {
      speed = std::max(speed, std::hypot(s.vel_x[c], s.vel_y[c], s.vel_z[c]));
    }
    const Columns cols = slab_columns(s);
    INFO((euler ? "Euler" : "Lagrange") << ": |v_y|, |v_z| at most " << cols.transverse / speed
                                         << " of the largest speed, columns " << cols.spread);
    CHECK(r.regrids >= 10);
    CHECK(cols.transverse <= 1e-11 * speed);
    CHECK(cols.spread <= 1e-11);
  }
}

TEST_CASE("hydro_run: a uniform Woodward-Colella slab stays 1D in Euler mode (gate item 6)",
          "[app][integration]") {
  // Task 42: decks/amr/woodward_colella_125.json on 125 x 2 x 2 cubes (y and
  // z 0.016), no AMR, in Euler mode with the second-order remap, to t =
  // 0.01. As the rarefaction reaches the left wall, the wall cells are hot,
  // near rest and the maximum of rho eps over their stencil; their momentum
  // correction heats them by the kinetic energy the projection loses (H,
  // Eq. 17). With Eq. 18's upper bound on E + H their FCR coefficient was
  // their column's round-off over H's weak slope, and each remap fed it
  // back: 1e-11 crossed at step 65, the layers 4.5e-7 apart in density and
  // |v_y|, |v_z| 4.0e-9 of the largest speed at t = 0.01. With the FCR's
  // two coefficients (remap::remap, decisions.md "FCR") item 6's bounds
  // hold: |v_y|, |v_z| at most 1e-11 of the largest speed, the densities of
  // each x column (all its layers) within 1e-11. Measured: 3.9e-16 and
  // 5.4e-15.
  json deck = read_deck_json("amr/woodward_colella_125");
  deck["mesh"]["cells"] = {125, 2, 2};
  deck["mesh"]["max"] = {1.0, 0.016, 0.016};
  for (json& r : deck["initial"]["regions"]) {
    r["max"][1] = 0.016;
    r["max"][2] = 0.016;
  }
  deck["time"]["t_end"] = 0.01;
  deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
  deck["output"] = {{"log_every", 0}};
  std::ostringstream log;
  const auto r = hydro::app::run(parse_deck(deck.dump()), log);
  const HydroState& s = r.state;
  REQUIRE(r.t == 0.01);
  double speed = 0.0;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    speed = std::max(speed, std::hypot(s.vel_x[c], s.vel_y[c], s.vel_z[c]));
  }
  const Columns cols = slab_columns(s);
  INFO("|v_y|, |v_z| at most " << cols.transverse / speed << " of the largest speed, columns "
                                << cols.spread);
  CHECK(cols.x.size() == 125);
  CHECK(cols.transverse <= 1e-11 * speed);
  CHECK(cols.spread <= 1e-11);
}

TEST_CASE("hydro_run: Sod with static AMR regions conserves and stays 1D", "[app][integration]") {
  // Task 37: decks/sod.json (100 x 2 x 2) at order-2 hydro with walls at
  // both ends, so mass and energy are conserved, and AMR from static regions:
  // x in [0.3, 0.8) to level 1 until t = 0.15, [0.45, 0.6) to level 2 from
  // 0.02 to 0.1, regridding every 10 steps. The mesh is back to 100 x 2 x 2
  // at the end, the flow 1D. Measured: 22 regrids, 617 steps, L1 5.39e-3
  // against 7.16e-3 for the same deck without AMR (the finer cells, until
  // they coarsen), conservation to 1e-15.
  json deck = read_deck_json("sod");
  deck["boundaries"]["x_min"] = "symmetry";
  deck["boundaries"]["x_max"] = "symmetry";
  deck["scheme"] = {{"order", 2}};
  deck["amr"] = json::parse(R"({"stride": 10, "regions": [
      {"min": [0.3, -1, -1], "max": [0.8, 1, 1], "level": 1, "until": 0.15},
      {"min": [0.45, -1, -1], "max": [0.6, 1, 1], "level": 2, "from": 0.02, "until": 0.1}]})");
  std::ostringstream log;
  const Deck d = parse_deck(deck.dump());
  const auto r = hydro::app::run(d, log);
  CHECK(r.regrids >= 10);
  CHECK(r.amr_refused == 0);
  const Columns cols = slab_columns(r.state);
  REQUIRE(cols.x.size() == 100);
  CHECK(cols.transverse < 1e-12);
  CHECK(cols.spread < 1e-12);
  const HydroState start = hydro::app::initial_state(d);
  double m0 = 0.0, m1 = 0.0, e0 = 0.0, e1 = 0.0;
  for (Index c = 0; c < start.mesh.num_cells(); ++c) {
    m0 += start.mass[c];
    e0 += start.mass[c] * start.total_energy[c];
  }
  for (Index c = 0; c < r.state.mesh.num_cells(); ++c) {
    m1 += r.state.mass[c];
    e1 += r.state.mass[c] * r.state.total_energy[c];
  }
  CHECK_THAT(m1, WithinRel(m0, 1e-13));
  CHECK_THAT(e1, WithinRel(e0, 1e-13));
  const json oracle = read_oracle("sod");
  const auto rho_ex = oracle["density"].get<std::vector<double>>();
  double l1 = 0.0;
  for (std::size_t i = 0; i < cols.x.size(); ++i) {
    l1 += std::abs(cols.density[i] - exact_at(oracle, rho_ex, cols.x[i])) * 0.01;
  }
  INFO("L1 " << l1);
  CHECK(l1 < 0.006);
}

#ifdef HYDRO_MPIEXEC
namespace {

// mpiexec, from this process: its environment is that of an MPI singleton
// (test_main.cpp holds a sync::Session), whose Open MPI variables would make
// the new launch believe it runs inside this one.
std::string mpiexec(int ranks) {
  return std::string("unset $(env | grep -oE '^(OMPI|PMIX|ORTE|OPAL)_[A-Za-z0-9_]*'); \"") +
         HYDRO_MPIEXEC + "\" " + HYDRO_MPIEXEC_NUMPROC_FLAG + " " + std::to_string(ranks) + " " +
         HYDRO_MPIEXEC_FLAGS;
}

// What hydro_run printed and wrote on 1, 2 and 4 ranks.
struct RankRuns {
  std::vector<std::string> dumps;   // empty for a failing run
  std::vector<std::string> logs;    // its stdout (rank 0's)
  std::vector<std::string> errors;  // its stderr's lines from hydro_run
};

// Runs the deck under mpiexec on 1, 2 and 4 ranks, `threads` OpenMP threads
// each; a run must exit with 0, or non-zero with `fails`.
RankRuns run_ranks(const std::string& name, json deck, bool fails = false,
                   const std::vector<int>& ranks = {1, 2, 4}, int threads = 1) {
  const auto dir = std::filesystem::temp_directory_path();
  const auto slurp = [](const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  const auto deck_path = (dir / ("hydro_test_ranks_" + name + ".json")).string();
  const json output = deck.value("output", json::object());
  deck["output"] = {{"log_every", output.value("log_every", 0)}};
  std::ofstream(deck_path) << deck.dump();
  RankRuns runs;
  for (const int n : ranks) {
    const auto base = (dir / ("hydro_test_ranks_" + name + "_" + std::to_string(n))).string();
    const std::string log = base + ".log", err = base + ".err";
    // The dump path is the same for every rank count, so the logs can match.
    const std::string shared = (dir / ("hydro_test_ranks_" + name + "_dump.json")).string();
    std::filesystem::remove(shared);
    const std::string cmd = "export OMP_NUM_THREADS=" + std::to_string(threads) + "; " +
                            mpiexec(n) + " \"" + HYDRO_RUN_EXE + "\" \"" + deck_path + "\" \"" +
                            shared + "\" > \"" + log + "\" 2> \"" + err + "\"";
    const int status = std::system(cmd.c_str());
    INFO(name << " on " << n << " ranks: " << slurp(err));
    if (fails) {
      CHECK(status != 0);
    } else {
      REQUIRE(status == 0);
      runs.dumps.push_back(slurp(shared));
    }
    runs.logs.push_back(slurp(log));
    // hydro_run's own lines (mpiexec adds its notice of the exit, which
    // names whichever rank exited first).
    std::string errors;
    std::istringstream lines(slurp(err));
    for (std::string line; std::getline(lines, line);) {
      if (line.rfind("hydro_run: ", 0) == 0) errors += line + '\n';
    }
    runs.errors.push_back(errors);
    for (const auto& path : {shared, log, err}) std::filesystem::remove(path);
  }
  std::filesystem::remove(deck_path);
  return runs;
}

// Every entry the same, and the first not empty.
void check_same(const std::vector<std::string>& v) {
  REQUIRE(!v.empty());
  CHECK(!v[0].empty());
  for (std::size_t i = 1; i < v.size(); ++i) CHECK(v[i] == v[0]);
}

}  // namespace

TEST_CASE("hydro_run: every forest deck gives the same dump on 1, 2 and 4 ranks",
          "[app][integration][ranks]") {
  // Task 40, Tier 3 (decisions.md, "Testing"): each rank's mesh holds its
  // cells and one layer of ghosts, every node gather sums in global cell
  // order and the only reductions are min and max, so the dumps (rank 0's,
  // in global order) are one rank's, bit for bit, and so are the logs. Every
  // forest deck of decks/, cut to about 30 steps; the AMR decks regrid every
  // 5 steps. A forest deck added to decks/ must be added here (the layout
  // decks, the eighth sphere's blocks, among them).
  const std::map<std::string, double> t_end = {
      {"leblanc", 0.387},
      {"noh", 0.00351},
      {"saltzman", 0.00351},
      {"sod", 0.0339},
      {"sod_euler", 0.0261},
      {"sod_uneven", 0.0316},
      {"taylor_green", 0.190},
      {"amr/sedov_amr", 0.00144},
      {"amr/sod_200", 0.0164},
      {"amr/sod_amr", 0.0164},
      {"amr/woodward_colella_125", 0.000747},
      {"amr/woodward_colella_500", 0.000186},
      {"amr/woodward_colella_amr", 0.000186},
      {"convergence/kidder_10", 0.0374},
      {"convergence/kidder_20", 0.0187},
      {"convergence/kidder_40", 0.00938},
      {"convergence/kidder_z4_10", 0.0374},
      {"convergence/kidder_z4_20", 0.0187},
      {"convergence/kidder_z4_40", 0.00938},
      {"convergence/leblanc_225", 0.387},
      {"convergence/leblanc_450", 0.193},
      {"convergence/leblanc_900", 0.0968},
      {"convergence/leblanc_layer_225", 0.0140},
      {"convergence/leblanc_layer_450", 0.00703},
      {"convergence/leblanc_layer_900", 0.00351},
      {"convergence/noh_50", 0.00351},
      {"convergence/noh_100", 0.00351},
      {"convergence/noh_200", 0.00351},
      {"convergence/saltzman_50", 0.00351},
      {"convergence/saltzman_100", 0.00351},
      {"convergence/saltzman_200", 0.00351},
      {"convergence/sedov_30", 0.0235},
      {"convergence/sedov_60", 0.00589},
      {"convergence/sedov_120", 0.00147},
      {"convergence/sod_50", 0.0679},
      {"convergence/sod_100", 0.0339},
      {"convergence/sod_200", 0.0169},
      {"spherical/kidder_shell_10", 0.0477},
      {"spherical/kidder_shell_20", 0.0240},
      {"spherical/kidder_shell_40", 0.0020},  // 768,000 cells: ~5 steps
      {"spherical/sedov_cube_20", 0.0154},
      {"spherical/sedov_cube_40", 0.00273},
      {"spherical/sedov_cube_80", 0.000482},
      {"spherical/sedov_eighth_20", 0.0117},
      {"spherical/sedov_eighth_40", 0.00273},
      {"spherical/sedov_eighth_80", 0.000482},
  };
  std::vector<std::string> missing;
  for (const auto& entry : std::filesystem::recursive_directory_iterator(DECK_DIR)) {
    if (entry.path().extension() != ".json") continue;
    std::ifstream in(entry.path());
    const json deck = json::parse(in);
    // A layout is always a forest.
    if (!deck.contains("mesh") || (deck["mesh"].value("producer", "structured") != "forest" &&
                                   !deck["mesh"].contains("layout"))) {
      continue;
    }
    const std::string name =
        std::filesystem::relative(entry.path(), DECK_DIR).replace_extension().string();
    if (t_end.count(name) == 0) missing.push_back(name);
  }
  CHECK(missing.empty());
  for (const auto& [name, t] : t_end) {
    SECTION(name) {
      json deck = read_deck_json(name);
      deck["time"]["t_end"] = t;
      if (deck.contains("amr")) deck["amr"]["stride"] = 5;
      const RankRuns runs = run_ranks(std::filesystem::path(name).filename().string(), deck);
      check_same(runs.dumps);
      check_same(runs.logs);
    }
  }
  SECTION("Sedov on an octant at order 2, the limiter's mirror images") {
    // Task 49d: the walls' planes and the images across their edges and
    // corner, the ranks' boundaries reaching the walls (the spherical decks
    // above run at order 1).
    json deck = read_deck_json("spherical/sedov_cube_20");
    deck["mesh"]["cells"] = {8, 8, 8};
    deck["mesh"]["max"] = {0.6, 0.6, 0.6};
    deck["scheme"] = {{"order", 2}};
    deck["time"]["t_end"] = 0.1;
    const RankRuns runs = run_ranks("octant_o2", deck);
    check_same(runs.dumps);
    check_same(runs.logs);
  }
}

TEST_CASE("hydro_run: the retry, the entropy limiter, threads and failures on 1, 2 and 4 ranks",
          "[app][integration][ranks]") {
  SECTION("a second-order step redone at first order, inside the step or by its result") {
    // The retry is collective: the failure is found on the rank that owns
    // the cell and every rank redoes the step (decisions.md, "Numerical
    // failure policy").
    json wc = read_deck_json("amr/woodward_colella_125");
    wc["scheme"] = {{"order", 2}, {"limiter", "none"}};
    wc["time"]["cfl"] = 1.5;
    wc["time"]["t_end"] = 0.001;
    RankRuns runs = run_ranks("retry_wc", wc);
    check_same(runs.dumps);
    check_same(runs.logs);
    CHECK_THAT(runs.logs[2], ContainsSubstring("step 2 from t = 0.000320713 redone at first order: "
                                               "cell 14 has negative internal energy"));
    json sod = read_deck_json("sod");
    sod["scheme"] = {{"order", 2}};
    sod["time"]["cfl"] = 2.0;
    sod["time"]["t_end"] = 0.02;
    runs = run_ranks("retry_sod", sod);
    check_same(runs.dumps);
    check_same(runs.logs);
    CHECK_THAT(runs.logs[2], ContainsSubstring("step 1 from t = 0 redone at first order: "
                                               "cell 201 has non-positive volume"));
  }
  SECTION("the entropy limiter firing, in Euler mode") {
    json deck = read_deck_json("amr/woodward_colella_125");
    deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    deck["time"]["t_end"] = 0.026;
    const RankRuns runs = run_ranks("limiter", deck);
    check_same(runs.dumps);
    check_same(runs.logs);
    CHECK_THAT(runs.logs[2],
               ContainsSubstring(", 11 cell-stages with the velocity reconstruction"));
  }
  SECTION("ranks and threads together") {
    // 2 ranks of 2 threads give one rank's dump.
    json deck = read_deck_json("amr/sod_amr");
    deck["ale"] = {{"mode", "euler"}, {"remap_order", 2}};
    deck["time"]["t_end"] = 0.03;
    const RankRuns one = run_ranks("threads_1", deck, false, {1});
    const RankRuns two = run_ranks("threads_2", deck, false, {2}, 2);
    check_same({one.dumps[0], two.dumps[0]});
  }
  SECTION("fewer leaves than ranks, AMR included") {
    // 3 base cells on 4 ranks: a rank with no cell until the first regrid
    // refines one (8 children, kept together), and after the last coarsens
    // it back.
    json deck = read_deck_json("sod");
    deck["mesh"]["cells"] = {3, 1, 1};
    deck["scheme"] = {{"order", 2}};
    deck["time"]["t_end"] = 0.05;
    deck["amr"] = json::parse(R"({"stride": 2, "regions": [
        {"min": [0.3, -1, -1], "max": [0.7, 1, 1], "level": 1, "until": 0.03}]})");
    const RankRuns runs = run_ranks("tiny", deck);
    check_same(runs.dumps);
    check_same(runs.logs);
  }
  SECTION("a failing run names the same cell") {
    // Sod at cfl 3 tangles in step 2: the run names the lowest tangled cell
    // in global order on any number of ranks, and every rank stops there.
    json deck = read_deck_json("sod");
    deck["time"]["cfl"] = 3.0;
    const RankRuns runs = run_ranks("tangled", deck, true);
    check_same(runs.errors);
    CHECK_THAT(runs.errors[0], ContainsSubstring("step 2 "));
    CHECK_THAT(runs.errors[0], ContainsSubstring(" has non-positive volume"));
  }
  SECTION("what runs on one rank only") {
    // The structured mesh (decisions.md: no MPI on the hand-rolled mesh) and
    // probes, refused before the first step on every rank.
    json deck = read_deck_json("sod");
    deck["mesh"]["producer"] = "structured";
    RankRuns runs = run_ranks("structured", deck, true, {2});
    CHECK_THAT(runs.errors[0], ContainsSubstring("the structured mesh runs on one rank"));
    deck = read_deck_json("sod");
    const auto dir = std::filesystem::temp_directory_path();
    const std::string deck_path = (dir / "hydro_test_ranks_probe.json").string();
    std::ofstream(deck_path) << deck.dump();
    const std::string err = (dir / "hydro_test_ranks_probe.err").string();
    const std::string cmd = "export OMP_NUM_THREADS=1; " + mpiexec(2) + " \"" + HYDRO_RUN_EXE +
                            "\" \"" + deck_path + "\" \"" + deck_path +
                            ".dump\" --probe 3 > /dev/null 2> \"" + err + "\"";
    CHECK(std::system(cmd.c_str()) != 0);
    std::ifstream in(err);
    const std::string message((std::istreambuf_iterator<char>(in)), {});
    CHECK_THAT(message, ContainsSubstring("probe: probes run on one rank"));
    for (const auto& path : {deck_path, deck_path + ".dump", err}) std::filesystem::remove(path);
  }
}
#endif
