#include "driver.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr.hpp"
#include "criteria.hpp"
#include "dump.hpp"
#include "eos.hpp"
#include "forest.hpp"
#include "layouts.hpp"
#include "mesh.hpp"
#include "remap.hpp"
#include "scheme.hpp"
#include "sync.hpp"
#include "timestep.hpp"

namespace hydro::app {

using lagrangian::HydroState;
using lagrangian::Vec3;
using mesh::Index;

static_assert(io::kLayoutPlaneX == forest::kPlaneX && io::kLayoutOuter == forest::kOuter &&
                  io::kLayoutPlaneY == forest::kPlaneY && io::kLayoutInner == forest::kInner &&
                  io::kLayoutPlaneZ == forest::kPlaneZ,
              "the deck's layout sides are not forest/layouts.hpp's tags");

namespace {

bool inside(const io::Region& r, const Vec3& x) {
  for (int d = 0; d < 3; ++d) {
    if (x[d] < r.min[d] || x[d] >= r.max[d]) return false;
  }
  return true;
}

// Deposits the deck's energy spike (io::EnergySpike) into s: a line source
// along z through its point, into the cells with a node on that line, or a
// point source, into the cells with a node at the point.
void deposit_energy_spike(const io::Deck& deck, HydroState& s) {
  const io::EnergySpike& spike = *deck.energy_spike;
  const mesh::Mesh& m = s.mesh;
  // The box's diagonal, or that of a layout's [0, radius]^3.
  const double size = deck.layout ? std::sqrt(3.0) * deck.layout->radius
                                  : std::hypot(deck.mesh.x_max - deck.mesh.x_min,
                                               deck.mesh.y_max - deck.mesh.y_min,
                                               deck.mesh.z_max - deck.mesh.z_min);
  const double tol = 1e-12 * size;
  const bool point = spike.energy > 0.0;
  // The cells' mass is summed in global cell order: this rank's cells', then
  // every rank's in rank order (mesh::Partition).
  std::vector<Index> cells;
  std::vector<double> owned_masses;
  for (Index c = 0; c < m.num_cells(); ++c) {
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    const bool touches = std::any_of(nodes.begin(), nodes.end(), [&](Index p) {
      const double dx = m.node_x[p] - spike.at[0], dy = m.node_y[p] - spike.at[1];
      return (point ? std::hypot(dx, dy, m.node_z[p] - spike.at[2]) : std::hypot(dx, dy)) <= tol;
    });
    if (!touches) continue;
    cells.push_back(c);
    if (m.owns_cell(c)) owned_masses.push_back(s.mass[c]);
  }
  const std::vector<double> masses = mesh::all_gather(m, owned_masses);
  double mass = 0.0;
  for (const double cell_mass : masses) mass += cell_mass;
  if (masses.empty()) {
    std::ostringstream msg;
    if (point) {
      msg << "initial_state: no cell has a node at the energy spike's point (x, y, z) = ("
          << spike.at[0] << ", " << spike.at[1] << ", " << spike.at[2] << ")";
    } else {
      msg << "initial_state: no cell has a node on the energy spike's line (x, y) = ("
          << spike.at[0] << ", " << spike.at[1] << ")";
    }
    throw std::runtime_error(msg.str());
  }
  const double energy =
      point ? spike.energy : spike.energy_per_length * (deck.mesh.z_max - deck.mesh.z_min);
  const double eps = energy / mass;
  for (const Index c : cells) {
    s.total_energy[c] = eps + 0.5 * (s.vel_x[c] * s.vel_x[c] + s.vel_y[c] * s.vel_y[c] +
                                     s.vel_z[c] * s.vel_z[c]);
  }
}

constexpr double kPi = 3.14159265358979323846;

void check_probe_ids(const std::vector<Index>& ids, Index count, const char* what) {
  for (const Index id : ids) {
    if (id < 0 || id >= count) {
      throw std::invalid_argument(std::string("probe: ") + what + " " + std::to_string(id) +
                                  " is not in [0, " + std::to_string(count) + ")");
    }
  }
}

// The probe lines of `probes` at this step (see Probes in driver.hpp).
void write_probes(const Probes& probes, const HydroState& s, const eos::EOS& eos,
                  const std::vector<Vec3>& node_velocity, long step, double t, double dt) {
  const mesh::Mesh& m = s.mesh;
  if (!probes.cells.empty()) {
    const auto faces = lagrangian::cell_face_vectors(m);
    const auto thermo = lagrangian::cell_thermo(s, faces, eos);
    for (const Index c : probes.cells) {
      Vec3 centroid = {0.0, 0.0, 0.0};
      const mesh::IndexRange nodes = m.cell_nodes_of(c);
      for (const Index p : nodes) {
        centroid[0] += m.node_x[p] / nodes.size();
        centroid[1] += m.node_y[p] / nodes.size();
        centroid[2] += m.node_z[p] / nodes.size();
      }
      const double eps =
          s.total_energy[c] - 0.5 * (s.vel_x[c] * s.vel_x[c] + s.vel_y[c] * s.vel_y[c] +
                                     s.vel_z[c] * s.vel_z[c]);
      const nlohmann::ordered_json line = {
          {"cell", c},
          {"step", step},
          {"t", t},
          {"dt", dt},
          {"centroid", centroid},
          {"volume", lagrangian::cell_volume(m, c, faces)},
          {"mass", s.mass[c]},
          {"density", thermo.density[c]},
          {"velocity", {s.vel_x[c], s.vel_y[c], s.vel_z[c]}},
          {"pressure", thermo.pressure[c]},
          {"internal_energy", eps},
          {"sound_speed", thermo.sound_speed[c]},
      };
      *probes.out << line.dump() << '\n';
    }
  }
  for (const Index p : probes.nodes) {
    nlohmann::ordered_json line = {
        {"node", p},
        {"step", step},
        {"t", t},
        {"dt", dt},
        {"position", {m.node_x[p], m.node_y[p], m.node_z[p]}},
        {"velocity", nullptr},
    };
    if (!node_velocity.empty()) line["velocity"] = node_velocity[p];
    *probes.out << line.dump() << '\n';
  }
}

}  // namespace

Vec3 taylor_green_velocity(const io::TaylorGreen& tg, const Vec3& x) {
  return {tg.c1 * std::sin(kPi * x[0]) * std::cos(kPi * x[1]),
          -tg.c1 * std::cos(kPi * x[0]) * std::sin(kPi * x[1]), 0.0};
}

double taylor_green_pressure(const io::TaylorGreen& tg, const Vec3& x) {
  return 0.25 * tg.density * tg.c1 * tg.c1 *
             (std::cos(2.0 * kPi * x[0]) + std::cos(2.0 * kPi * x[1])) +
         tg.c2;
}

double taylor_green_source(const io::TaylorGreen& tg, double gamma, const Vec3& x) {
  return kPi * tg.density * tg.c1 * tg.c1 * tg.c1 / (4.0 * (gamma - 1.0)) *
         (std::cos(3.0 * kPi * x[0]) * std::cos(kPi * x[1]) -
          std::cos(3.0 * kPi * x[1]) * std::cos(kPi * x[0]));
}

double kidder_density(const io::Kidder& k, double gamma, double r) {
  const double g1 = gamma - 1.0;
  const double r_in2 = k.r_inner * k.r_inner, r_out2 = k.r_outer * k.r_outer, r2 = r * r;
  const double w_in = (r_out2 - r2) / (r_out2 - r_in2), w_out = (r2 - r_in2) / (r_out2 - r_in2);
  return std::pow(w_in * std::pow(k.rho_inner, g1) + w_out * std::pow(k.rho_outer, g1),
                  1.0 / g1);
}

double kidder_focus_time(const io::Kidder& k, double gamma) {
  const double g1 = gamma - 1.0;
  const double a_in2 = gamma * std::pow(k.rho_inner, g1);
  const double a_out2 = gamma * std::pow(k.rho_outer, g1);
  return std::sqrt(0.5 * g1 * (k.r_outer * k.r_outer - k.r_inner * k.r_inner) /
                   (a_out2 - a_in2));
}

double kidder_h(double t, double t_focus) {
  const double tau = t / t_focus;
  return std::sqrt(1.0 - tau * tau);
}

double kidder_exact_density(const io::Kidder& k, double gamma, double t, double r) {
  const double h = kidder_h(t, kidder_focus_time(k, gamma));
  const double h2 = h * h;
  return kidder_density(k, gamma, r / h) / (k.dim == 3 ? h2 * h : h2);
}

lagrangian::EnergySource energy_source(const io::Deck& deck) {
  switch (deck.source) {
    case io::EnergySourceType::TaylorGreen: {
      const io::TaylorGreen tg = *deck.taylor_green;
      const double gamma = deck.gamma;
      return [tg, gamma](const Vec3& x) { return taylor_green_source(tg, gamma, x); };
    }
    case io::EnergySourceType::None:
      break;
  }
  return {};
}

namespace {

// The deck's forest: its layout, refined at t = 0 by layer; or its brick,
// refined by mesh.refine and balanced. Then split evenly between the ranks.
forest::Forest initial_forest(const io::Deck& deck) {
  if (deck.layout) {
    const io::Layout& l = *deck.layout;
    forest::Forest f = forest::make_forest(
        l.type == io::LayoutType::EighthSphere
            ? forest::eighth_sphere(l.radius, l.cells)
            : forest::eighth_shell(l.r_inner, l.radius, l.cells));
    f.partition();
    return f;
  }
  forest::Forest f(deck.mesh.nx, deck.mesh.ny, deck.mesh.nz);
  if (!deck.refine.empty()) {
    f.refine(deck.mesh, [&](const Vec3& x) {
      int level = 0;
      for (const io::RefineRegion& r : deck.refine) {
        bool in = true;
        for (int d = 0; d < 3; ++d) in = in && x[d] >= r.min[d] && x[d] < r.max[d];
        if (in) level = std::max(level, r.level);
      }
      return level;
    });
    f.balance();
    f.partition();
  }
  return f;
}

// One flag per cell towards its target level at time t (io::Amr's regions):
// the highest level of the active regions containing its centroid, else 0.
std::vector<int> region_flags(const io::Amr& amr, const std::vector<int>& level,
                              const mesh::Mesh& m, double t) {
  std::vector<int> flag(level.size(), 0);
  for (Index c = 0; c < m.num_cells(); ++c) {
    Vec3 centroid = {0.0, 0.0, 0.0};
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      centroid[0] += m.node_x[p] / nodes.size();
      centroid[1] += m.node_y[p] / nodes.size();
      centroid[2] += m.node_z[p] / nodes.size();
    }
    int target = 0;
    for (const io::AmrRegion& r : amr.regions) {
      if (!(r.from <= t && t < r.until)) continue;
      bool in = true;
      for (int d = 0; d < 3; ++d) in = in && centroid[d] >= r.min[d] && centroid[d] < r.max[d];
      if (in) target = std::max(target, r.level);
    }
    flag[c] = target > level[c] ? 1 : target < level[c] ? -1 : 0;
  }
  return flag;
}

// The regrid's flags at time t: by the deck's regions, or by its criterion
// (amr::indicator, amr::flags) on the state s, with the boundaries at t.
std::vector<int> amr_flags(const io::Deck& deck, const std::vector<int>& level,
                           const HydroState& s, const eos::EOS& eos, double t,
                           const lagrangian::StepTopology& topology) {
  const io::Amr& amr = *deck.amr;
  if (!amr.criterion) return region_flags(amr, level, s.mesh, t);
  const io::AmrCriterion& c = *amr.criterion;
  const lagrangian::NodeNeighborhoods nbr = lagrangian::node_neighborhoods(s.mesh);
  const amr::Indicator ind = amr::indicator(
      s, bc::at_time(deck.boundaries, t), eos,
      c.type == io::AmrCriterionType::Adiff ? amr::Criterion::Adiff : amr::Criterion::Ao2, nbr,
      &topology);
  return amr::flags(ind, level, nbr, {c.threshold, c.coarsen_ratio, c.max_level, c.buffer},
                    &s.mesh);
}

// This rank's cells' entries of a per-cell array (mesh::Partition): the
// flags Forest::adapt takes.
std::vector<int> owned_entries(const mesh::Mesh& m, const std::vector<int>& v) {
  const mesh::Interval owned = m.owned_cells();
  return {v.begin() + owned.first, v.begin() + owned.last};
}

// What a regrid must conserve: total mass, momentum, total energy and
// volume, and the scales their changes are measured against (the momentum's,
// sum m |V|).
struct Totals {
  double mass = 0.0, energy = 0.0, volume = 0.0, momentum_scale = 0.0;
  Vec3 momentum = {0.0, 0.0, 0.0};
};
// Summed in global cell order over all ranks (mesh::Partition): every
// rank's cells gathered in rank order.
Totals totals(const HydroState& s) {
  const auto faces = lagrangian::cell_face_vectors(s.mesh);
  std::vector<std::array<double, 6>> mine;  // m, E, V, V_c
  for (const Index c : s.mesh.owned_cells()) {
    mine.push_back({s.mass[c], s.total_energy[c], lagrangian::cell_volume(s.mesh, c, faces),
                    s.vel_x[c], s.vel_y[c], s.vel_z[c]});
  }
  Totals t;
  for (const auto& cell : mesh::all_gather(s.mesh, mine)) {
    const double m = cell[0];
    const Vec3 v = {cell[3], cell[4], cell[5]};
    t.mass += m;
    t.energy += m * cell[1];
    t.volume += cell[2];
    for (int d = 0; d < 3; ++d) t.momentum[d] += m * v[d];
    t.momentum_scale += m * std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  }
  return t;
}

// The largest relative change from a to b of mass, momentum (each component
// against a's sum m |V|) and total energy; and of the volume.
std::pair<double, double> relative_changes(const Totals& a, const Totals& b) {
  double q = std::max(std::abs(b.mass - a.mass) / a.mass,
                      std::abs(b.energy - a.energy) / std::abs(a.energy));
  if (a.momentum_scale > 0.0) {
    for (int d = 0; d < 3; ++d) {
      q = std::max(q, std::abs(b.momentum[d] - a.momentum[d]) / a.momentum_scale);
    }
  }
  return {q, std::abs(b.volume - a.volume) / a.volume};
}

}  // namespace

namespace {

// The deck's mesh on the leaves of f, placed by the box's mapping (or the
// layout's blocks'), perturbed if the deck asks for it.
mesh::Mesh forest_mesh(const io::Deck& deck, const forest::Forest& f) {
  if (deck.layout) return std::move(f.mesh().mesh);
  mesh::Mesh m = std::move(f.mesh(deck.mesh).mesh);
  if (deck.perturbation == io::MeshPerturbation::Saltzman) {
    mesh::apply_saltzman_skew(m, deck.mesh);
  }
  return m;
}

}  // namespace

mesh::Mesh initial_mesh(const io::Deck& deck) {
  if (deck.producer == io::MeshProducer::Forest) return forest_mesh(deck, initial_forest(deck));
  if (sync::size() > 1) {
    throw std::invalid_argument(
        "initial_mesh: the structured mesh runs on one rank (use the forest producer)");
  }
  mesh::Mesh m = mesh::generate_structured_mesh(deck.mesh);
  if (deck.perturbation == io::MeshPerturbation::Saltzman) {
    mesh::apply_saltzman_skew(m, deck.mesh);
  }
  return m;
}

namespace {

// initial_state on the mesh m of the deck's box: this rank's cells, a
// ghost's state from its owner (mesh::Partition).
HydroState initial_state_on(const io::Deck& deck, mesh::Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  mesh::collectively(m, [&] {
    for (const Index c : m.owned_cells()) {
      Vec3 centroid = {0.0, 0.0, 0.0};
      const mesh::IndexRange nodes = m.cell_nodes_of(c);
      for (const Index p : nodes) {
        centroid[0] += m.node_x[p] / nodes.size();
        centroid[1] += m.node_y[p] / nodes.size();
        centroid[2] += m.node_z[p] / nodes.size();
      }
      io::RegionState st = deck.background;
      if (deck.taylor_green) {
        st.density = deck.taylor_green->density;
        st.velocity = taylor_green_velocity(*deck.taylor_green, centroid);
        st.pressure = taylor_green_pressure(*deck.taylor_green, centroid);
      }
      if (deck.kidder) {
        const double r = deck.kidder->dim == 3
                             ? std::hypot(centroid[0], centroid[1], centroid[2])
                             : std::hypot(centroid[0], centroid[1]);
        st.density = kidder_density(*deck.kidder, deck.gamma, r);
        st.velocity = {0.0, 0.0, 0.0};
        st.pressure = std::pow(st.density, deck.gamma);
      }
      if (deck.radial_profile) {
        const double r = std::hypot(centroid[0], centroid[1]);
        const auto [density, u, pressure] = io::radial_profile_at(*deck.radial_profile, r);
        st.density = density;
        st.velocity = {0.0, 0.0, 0.0};
        if (r > 0.0) st.velocity = {u * centroid[0] / r, u * centroid[1] / r, 0.0};
        st.pressure = pressure;
      }
      for (const io::Region& r : deck.regions) {
        if (inside(r, centroid)) st = r.state;
      }
      rho[c] = st.density;
      vx[c] = st.velocity[0];
      vy[c] = st.velocity[1];
      vz[c] = st.velocity[2];
      eps[c] = st.pressure / ((deck.gamma - 1.0) * st.density);
    }
  });
  if (m.partition) {
    std::vector<std::array<double, 5>> state(n);
    for (std::size_t c = 0; c < n; ++c) state[c] = {rho[c], vx[c], vy[c], vz[c], eps[c]};
    mesh::sync_ghost_cells(m, state);
    for (std::size_t c = 0; c < n; ++c) {
      rho[c] = state[c][0];
      vx[c] = state[c][1];
      vy[c] = state[c][2];
      vz[c] = state[c][3];
      eps[c] = state[c][4];
    }
  }
  HydroState s = lagrangian::make_state(std::move(m), rho, vx, vy, vz, eps);
  if (deck.energy_spike) deposit_energy_spike(deck, s);
  return s;
}

// The initial adaptation of a deck with an AMR criterion (decisions.md, "AMR
// criteria"): at t = 0, at most max_level times, the criterion's flags on the
// initial state with every cell counted as moving (Eq. 27 would refine
// nothing at rest), refinements only, applied to f, and the deck's initial
// state sampled on the new mesh (there is nothing to remap yet); until no
// cell is refined. Returns the state on f's final leaves.
HydroState initial_adaptation(const io::Deck& deck, const eos::EOS& eos, forest::Forest& f,
                              HydroState s) {
  const io::AmrCriterion& c = *deck.amr->criterion;
  for (int pass = 0; pass < c.max_level; ++pass) {
    const std::vector<int> level = f.mesh(deck.mesh).cell_level;
    const lagrangian::NodeNeighborhoods nbr = lagrangian::node_neighborhoods(s.mesh);
    amr::Indicator ind = amr::indicator(
        s, bc::at_time(deck.boundaries, 0.0), eos,
        c.type == io::AmrCriterionType::Adiff ? amr::Criterion::Adiff : amr::Criterion::Ao2, nbr);
    ind.moving.assign(ind.moving.size(), true);
    std::vector<int> flag = owned_entries(
        s.mesh, amr::flags(ind, level, nbr, {c.threshold, c.coarsen_ratio, c.max_level, c.buffer},
                           &s.mesh));
    for (int& x : flag) x = std::max(x, 0);
    if (!mesh::global_any(s.mesh, std::find(flag.begin(), flag.end(), 1) != flag.end())) break;
    f.adapt(flag);
    f.partition();
    s = initial_state_on(deck, forest_mesh(deck, f));
  }
  return s;
}

}  // namespace

HydroState initial_state(const io::Deck& deck) {
  return initial_state_on(deck, initial_mesh(deck));
}

RunResult run(const io::Deck& deck, std::ostream& log, const Probes& probes) {
  const eos::IdealGasEOS eos(deck.gamma);
  const lagrangian::EnergySource source = energy_source(deck);
  RunResult r{initial_state(deck), 0.0, 0};
  const bool probing =
      probes.out != nullptr && !(probes.cells.empty() && probes.nodes.empty());
  if (probing && sync::size() > 1) {
    throw std::invalid_argument("probe: probes run on one rank");
  }
  check_probe_ids(probes.cells, r.state.mesh.num_cells(), "cell");
  check_probe_ids(probes.nodes, r.state.mesh.num_nodes(), "node");
  std::vector<Vec3> node_velocity;  // of the last step; none before the first
  // AMR: the forest and its leaves' topology (its mesh is r.state.mesh).
  std::optional<forest::Forest> forest;
  forest::ForestMesh amr_topology;
  if (deck.amr) {
    if (probing) throw std::invalid_argument("probe: an AMR deck's cell and node ids change");
    forest = initial_forest(deck);
    if (deck.amr->criterion) {
      r.state = initial_adaptation(deck, eos, *forest, std::move(r.state));
    }
    amr_topology = forest->mesh(deck.mesh);
    amr_topology.mesh = mesh::Mesh{};
  }
  // The node corners and the SP-V limiters' stencils and walls, fixed by the
  // mesh topology (until a regrid changes it).
  lagrangian::StepTopology topology =
      lagrangian::step_topology(r.state.mesh, deck.scheme, deck.boundaries);
  // Indirect Euler: the mesh every step is remapped back to, and the remap's
  // stencils (Euler-AMR: the regridded mesh, after each regrid).
  const bool euler = deck.ale.mode == io::AleMode::Euler;
  remap::Positions reference = remap::positions(r.state.mesh);
  lagrangian::NodeNeighborhoods remap_stencils;
  if (euler) remap_stencils = lagrangian::node_neighborhoods(r.state.mesh);
  double dt_prev = deck.dt_initial;
  double dt = 0.0;
  if (probing) write_probes(probes, r.state, eos, node_velocity, 0, r.t, 0.0);
  std::size_t next_dump = 0;  // deck.dumps[next_dump] is the next to write
  while (r.t < deck.t_end) {
    if (r.steps >= deck.max_steps) {
      std::ostringstream msg;
      msg << "run: max_steps = " << deck.max_steps << " reached at t = " << r.t
          << " < t_end = " << deck.t_end;
      throw std::runtime_error(msg.str());
    }
    try {
      dt = timestep::stable_dt(r.state, eos, node_velocity, dt_prev, deck.timestep);
      // The growth limit applies to the stable dt, not to a final step cut short.
      dt_prev = dt;
      // The step lands exactly on the next dump's time, else on t_end.
      const double target =
          next_dump < deck.dumps.size() ? deck.dumps[next_dump].t : deck.t_end;
      const bool last = dt >= target - r.t;
      if (last) dt = target - r.t;
      if (deck.scheme.order == 1) {
        node_velocity = lagrangian::scheme_step(r.state, deck.boundaries, eos, r.t, dt,
                                                 deck.scheme, source, node_velocity, &topology);
      } else {
        // A second-order step whose numbers fail, inside it or in its result,
        // is redone at first order, from the same state with the same dt
        // (decisions.md, "Numerical failure policy").
        lagrangian::MovingParts start = lagrangian::moving_parts(r.state);
        try {
          long limited = 0;
          std::vector<Vec3> v = lagrangian::scheme_step(r.state, deck.boundaries, eos, r.t, dt,
                                                        deck.scheme, source, node_velocity,
                                                        &topology, &limited);
          // Its result checked here, not first by what follows (a remap, a
          // regrid, the next step's timestep controller); kept only if it
          // passes.
          lagrangian::cell_thermo(r.state, lagrangian::cell_face_vectors(r.state.mesh), eos);
          node_velocity = std::move(v);
          r.entropy_limited += limited;
        } catch (const lagrangian::NumericalFailure& second) {
          lagrangian::restore(r.state, std::move(start));
          lagrangian::Scheme first = deck.scheme;
          first.order = 1;
          try {
            node_velocity = lagrangian::scheme_step(r.state, deck.boundaries, eos, r.t, dt,
                                                     first, source, node_velocity, &topology);
            // Its result checked now too, so that the run fails here, with
            // both errors.
            lagrangian::cell_thermo(r.state, lagrangian::cell_face_vectors(r.state.mesh), eos);
          } catch (const std::runtime_error& e) {
            throw std::runtime_error(std::string(e.what()) + " (redone at first order; at " +
                                     "second order: " + second.what() + ")");
          }
          ++r.first_order_steps;
          log << "step " << r.steps + 1 << " from t = " << r.t
              << " redone at first order: " << second.what() << '\n';
        }
      }
      if (euler) {
        const remap::RemapStats stats = remap::remap(r.state, reference, deck.boundaries,
                                                     deck.ale.remap_order, remap_stencils);
        r.remap_substeps += stats.substeps;
        r.remap_limited_faces += stats.limited_faces;
        r.remap_energy_limited_cells += stats.energy_limited_cells;
        r.remap_zeroed_cells += stats.zeroed_cells;
      }
      r.t = last ? target : r.t + dt;
      if (deck.amr && (r.steps + 1) % deck.amr->stride == 0 && r.t < deck.t_end) {
        const Totals before = totals(r.state);
        const amr::RegridStats stats = amr::regrid(
            *forest, amr_topology, r.state, node_velocity,
            owned_entries(r.state.mesh,
                          amr_flags(deck, amr_topology.cell_level, r.state, eos, r.t, topology)),
            deck.boundaries, deck.amr->remap_order);
        if (stats.refined > 0 || stats.coarsened > 0) {
          ++r.regrids;
          // The leaves evenly over the ranks again, families together
          // (paper Sec. 4.1.2).
          amr::repartition(*forest, amr_topology, r.state, node_velocity);
          topology = lagrangian::step_topology(r.state.mesh, deck.scheme, deck.boundaries);
          if (euler) {
            reference = remap::positions(r.state.mesh);
            remap_stencils = lagrangian::node_neighborhoods(r.state.mesh);
          }
          const auto [q, v] = relative_changes(before, totals(r.state));
          r.amr_conservation = std::max(r.amr_conservation, q);
          r.amr_volume_change = std::max(r.amr_volume_change, v);
        }
        r.amr_max_cells =
            std::max(r.amr_max_cells, static_cast<long>(r.state.mesh.global_num_cells()));
        r.amr_refined += stats.refined;
        r.amr_coarsened += stats.coarsened;
        r.amr_refused += stats.refused;
        r.amr_held += stats.held;
        r.amr_first_order += stats.first_order;
        r.amr_ale_substeps += stats.ale_substeps;
        if (stats.refused > 0) {
          log << "regrid at step " << r.steps + 1 << ", t = " << r.t << ": " << stats.refused
              << " coarsening" << (stats.refused > 1 ? "s" : "")
              << " refused (a cell would be tangled)\n";
        }
      }
    } catch (const std::runtime_error& e) {
      std::ostringstream msg;
      msg << "run: step " << r.steps + 1 << " from t = " << r.t << " failed: " << e.what();
      throw std::runtime_error(msg.str());
    }
    ++r.steps;
    if (probing) write_probes(probes, r.state, eos, node_velocity, r.steps, r.t, dt);
    if (deck.log_every > 0 && r.steps % deck.log_every == 0) {
      log << "step " << r.steps << "  t = " << r.t << "  dt = " << dt;
      if (deck.amr) log << "  cells = " << r.state.mesh.global_num_cells();
      log << '\n';
    }
    if (next_dump < deck.dumps.size() && r.t == deck.dumps[next_dump].t) {
      const io::DumpRequest& d = deck.dumps[next_dump++];
      io::write_dump(d.path, r.state, eos, r.t, r.steps);
      log << "wrote " << d.path << " at t = " << r.t << ", step " << r.steps << '\n';
    }
  }
  log << "done: " << r.steps << " steps, t = " << r.t << ", last dt = " << dt;
  if (euler) {
    log << ", " << r.remap_substeps << " remaps (FCR: " << r.remap_limited_faces
        << " faces limited, " << r.remap_energy_limited_cells
        << " cells' mass and momentum limited by the corrected energy, " << r.remap_zeroed_cells
        << " zeroed)";
  }
  if (deck.amr) {
    log << ", " << r.regrids << " regrids (" << r.amr_refined << " cells refined, "
        << r.amr_coarsened << " families coarsened, " << r.amr_refused << " refused, "
        << r.amr_held << " held off non-star cells, "
        << r.amr_first_order << " refined at first order; " << r.amr_ale_substeps
        << " preprocessing remaps; at most " << r.amr_max_cells
        << " cells after a regrid; relative changes across a regrid at most "
        << r.amr_conservation << " in mass, momentum and energy, " << r.amr_volume_change
        << " in volume), " << r.state.mesh.global_num_cells() << " cells";
  }
  if (r.entropy_limited > 0) {
    log << ", " << r.entropy_limited << " cell-stage" << (r.entropy_limited > 1 ? "s" : "")
        << " with the velocity reconstruction set to first order by the entropy limiter";
  }
  if (r.first_order_steps > 0) {
    log << ", " << r.first_order_steps << " step" << (r.first_order_steps > 1 ? "s" : "")
        << " redone at first order";
  }
  log << '\n';
  return r;
}

}  // namespace hydro::app
