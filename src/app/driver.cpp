#include "driver.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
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
#include "mesh.hpp"
#include "remap.hpp"
#include "scheme.hpp"
#include "timestep.hpp"

namespace hydro::app {

using lagrangian::HydroState;
using lagrangian::Vec3;
using mesh::Index;

namespace {

bool inside(const io::Region& r, const Vec3& x) {
  for (int d = 0; d < 3; ++d) {
    if (x[d] < r.min[d] || x[d] >= r.max[d]) return false;
  }
  return true;
}

// Deposits the deck's energy spike (io::EnergySpike) into s: a line source
// along z through its point, into the cells with a node on that line.
void deposit_energy_spike(const io::Deck& deck, HydroState& s) {
  const io::EnergySpike& spike = *deck.energy_spike;
  const mesh::Mesh& m = s.mesh;
  const double size = std::hypot(deck.mesh.x_max - deck.mesh.x_min,
                                 deck.mesh.y_max - deck.mesh.y_min,
                                 deck.mesh.z_max - deck.mesh.z_min);
  const double tol = 1e-12 * size;
  std::vector<Index> cells;
  double mass = 0.0;
  for (Index c = 0; c < m.num_cells(); ++c) {
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    const bool touches = std::any_of(nodes.begin(), nodes.end(), [&](Index p) {
      return std::hypot(m.node_x[p] - spike.at[0], m.node_y[p] - spike.at[1]) <= tol;
    });
    if (!touches) continue;
    cells.push_back(c);
    mass += s.mass[c];
  }
  if (cells.empty()) {
    std::ostringstream msg;
    msg << "initial_state: no cell has a node on the energy spike's line (x, y) = ("
        << spike.at[0] << ", " << spike.at[1] << ")";
    throw std::runtime_error(msg.str());
  }
  const double eps = spike.energy_per_length * (deck.mesh.z_max - deck.mesh.z_min) / mass;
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
  return kidder_density(k, gamma, r / h) / (h * h);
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

// The deck's forest: its brick, refined by mesh.refine and balanced.
forest::Forest initial_forest(const io::Deck& deck) {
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
  return amr::flags(ind, level, nbr, {c.threshold, c.coarsen_ratio, c.max_level, c.buffer});
}

// What a regrid must conserve: total mass, momentum, total energy and
// volume, and the scales their changes are measured against (the momentum's,
// sum m |V|).
struct Totals {
  double mass = 0.0, energy = 0.0, volume = 0.0, momentum_scale = 0.0;
  Vec3 momentum = {0.0, 0.0, 0.0};
};
Totals totals(const HydroState& s) {
  const auto faces = lagrangian::cell_face_vectors(s.mesh);
  Totals t;
  for (Index c = 0; c < s.mesh.num_cells(); ++c) {
    const double m = s.mass[c];
    const Vec3 v = {s.vel_x[c], s.vel_y[c], s.vel_z[c]};
    t.mass += m;
    t.energy += m * s.total_energy[c];
    t.volume += lagrangian::cell_volume(s.mesh, c, faces);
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

// What a step changes: the node positions and the cells' velocities and total
// energies (the masses are fixed). Saved before a second-order step, so that
// one that fails can be redone at first order from the same state.
struct StepStart {
  std::vector<double> x, y, z, vel_x, vel_y, vel_z, total_energy;
};
StepStart step_start(const HydroState& s) {
  return {s.mesh.node_x, s.mesh.node_y, s.mesh.node_z, s.vel_x, s.vel_y, s.vel_z,
          s.total_energy};
}
void restore(HydroState& s, StepStart&& start) {
  s.mesh.node_x = std::move(start.x);
  s.mesh.node_y = std::move(start.y);
  s.mesh.node_z = std::move(start.z);
  s.vel_x = std::move(start.vel_x);
  s.vel_y = std::move(start.vel_y);
  s.vel_z = std::move(start.vel_z);
  s.total_energy = std::move(start.total_energy);
}

}  // namespace

namespace {

// The deck's mesh on the leaves of f, perturbed if the deck asks for it.
mesh::Mesh forest_mesh(const io::Deck& deck, const forest::Forest& f) {
  mesh::Mesh m = std::move(f.mesh(deck.mesh).mesh);
  if (deck.perturbation == io::MeshPerturbation::Saltzman) {
    mesh::apply_saltzman_skew(m, deck.mesh);
  }
  return m;
}

}  // namespace

mesh::Mesh initial_mesh(const io::Deck& deck) {
  if (deck.producer == io::MeshProducer::Forest) return forest_mesh(deck, initial_forest(deck));
  mesh::Mesh m = mesh::generate_structured_mesh(deck.mesh);
  if (deck.perturbation == io::MeshPerturbation::Saltzman) {
    mesh::apply_saltzman_skew(m, deck.mesh);
  }
  return m;
}

namespace {

// initial_state on the mesh m of the deck's box.
HydroState initial_state_on(const io::Deck& deck, mesh::Mesh m) {
  const auto n = static_cast<std::size_t>(m.num_cells());
  std::vector<double> rho(n), vx(n), vy(n), vz(n), eps(n);
  for (Index c = 0; c < m.num_cells(); ++c) {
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
      st.density = kidder_density(*deck.kidder, deck.gamma, std::hypot(centroid[0], centroid[1]));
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
    std::vector<int> flag =
        amr::flags(ind, level, nbr, {c.threshold, c.coarsen_ratio, c.max_level, c.buffer});
    for (int& x : flag) x = std::max(x, 0);
    if (std::find(flag.begin(), flag.end(), 1) == flag.end()) break;
    f.adapt(flag);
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
  check_probe_ids(probes.cells, r.state.mesh.num_cells(), "cell");
  check_probe_ids(probes.nodes, r.state.mesh.num_nodes(), "node");
  const bool probing =
      probes.out != nullptr && !(probes.cells.empty() && probes.nodes.empty());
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
  // The node corners and the SP-V limiters' stencils, fixed by the mesh
  // topology (until a regrid changes it).
  lagrangian::StepTopology topology = lagrangian::step_topology(r.state.mesh, deck.scheme);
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
        // A second-order step whose numbers fail is redone at first order,
        // from the same state with the same dt (decisions.md, "Numerical
        // failure policy").
        StepStart start = step_start(r.state);
        try {
          node_velocity = lagrangian::scheme_step(r.state, deck.boundaries, eos, r.t, dt,
                                                   deck.scheme, source, node_velocity,
                                                   &topology);
        } catch (const lagrangian::NumericalFailure& second) {
          restore(r.state, std::move(start));
          lagrangian::Scheme first = deck.scheme;
          first.order = 1;
          try {
            node_velocity = lagrangian::scheme_step(r.state, deck.boundaries, eos, r.t, dt,
                                                     first, source, node_velocity, &topology);
            // Its result checked now (a step's is otherwise checked by the
            // next one), so that the run fails here, with both errors.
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
        r.remap_unbounded_cells += stats.unbounded_cells;
      }
      r.t = last ? target : r.t + dt;
      if (deck.amr && (r.steps + 1) % deck.amr->stride == 0 && r.t < deck.t_end) {
        const Totals before = totals(r.state);
        const amr::RegridStats stats = amr::regrid(
            *forest, amr_topology, deck.mesh, r.state, node_velocity,
            amr_flags(deck, amr_topology.cell_level, r.state, eos, r.t, topology),
            deck.boundaries, deck.amr->remap_order);
        if (stats.refined > 0 || stats.coarsened > 0) {
          ++r.regrids;
          topology = lagrangian::step_topology(r.state.mesh, deck.scheme);
          if (euler) {
            reference = remap::positions(r.state.mesh);
            remap_stencils = lagrangian::node_neighborhoods(r.state.mesh);
          }
          const auto [q, v] = relative_changes(before, totals(r.state));
          r.amr_conservation = std::max(r.amr_conservation, q);
          r.amr_volume_change = std::max(r.amr_volume_change, v);
        }
        r.amr_max_cells = std::max(r.amr_max_cells, static_cast<long>(r.state.mesh.num_cells()));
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
      if (deck.amr) log << "  cells = " << r.state.mesh.num_cells();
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
        << " faces limited, " << r.remap_unbounded_cells << " cells without an upper energy bound)";
  }
  if (deck.amr) {
    log << ", " << r.regrids << " regrids (" << r.amr_refined << " cells refined, "
        << r.amr_coarsened << " families coarsened, " << r.amr_refused << " refused, "
        << r.amr_held << " held off non-star cells, "
        << r.amr_first_order << " refined at first order; " << r.amr_ale_substeps
        << " preprocessing remaps; at most " << r.amr_max_cells
        << " cells after a regrid; relative changes across a regrid at most "
        << r.amr_conservation << " in mass, momentum and energy, " << r.amr_volume_change
        << " in volume), " << r.state.mesh.num_cells() << " cells";
  }
  if (r.first_order_steps > 0) {
    log << ", " << r.first_order_steps << " step" << (r.first_order_steps > 1 ? "s" : "")
        << " redone at first order";
  }
  log << '\n';
  return r;
}

}  // namespace hydro::app
