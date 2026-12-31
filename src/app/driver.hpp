#pragma once

#include <iosfwd>
#include <vector>

#include "deck.hpp"
#include "hydro.hpp"

namespace hydro::app {

// Taylor-Green vortex (Georges' thesis Sec. 3.2): the exact (stationary)
// velocity and pressure at x (Eqs. 3.4-3.5), and the energy source per unit
// volume that keeps them stationary (Eq. 3.6, Appendix B):
//   S = pi density c1^3 / (4 (gamma - 1))
//       (cos(3 pi x) cos(pi y) - cos(3 pi y) cos(pi x)).
lagrangian::Vec3 taylor_green_velocity(const io::TaylorGreen& tg, const lagrangian::Vec3& x);
double taylor_green_pressure(const io::TaylorGreen& tg, const lagrangian::Vec3& x);
double taylor_green_source(const io::TaylorGreen& tg, double gamma, const lagrangian::Vec3& x);

// Kidder's isentropic shell (Georges' thesis Sec. 3.6, decisions.md "v0.3
// test problems"). kidder_density: the initial density at radius r (Eq.
// 3.10), rho^(gamma-1) linear in r^2 between the shell's end values (P =
// rho^gamma). kidder_focus_time: Eq. 3.12, t_foc = sqrt((gamma - 1) / 2
// (r_out^2 - r_inn^2) / (a_out^2 - a_inn^2)), a^2 = gamma rho^(gamma-1).
// kidder_h: Eq. 3.11, h = sqrt(1 - (t / t_foc)^2), the homothety rate
// (R = h r). kidder_exact_density: the density at radius R and time t in d
// = k.dim dimensions, h^-d rho0(R / h) (rho0 extended by its formula outside
// the shell). The homothety solves Euler only at gamma = 1 + 2/d, 2 in 2D
// and 5/3 in 3D: at any other gamma it is not the exact solution.
double kidder_density(const io::Kidder& k, double gamma, double r);
double kidder_focus_time(const io::Kidder& k, double gamma);
double kidder_h(double t, double t_focus);
double kidder_exact_density(const io::Kidder& k, double gamma, double t, double r);

// The deck's mesh, from its producer (io::MeshProducer), the forest refined
// by the deck's mesh.refine boxes and 2:1 balanced, perturbed if the deck
// asks for it; or its layout's forest (forest::make_forest), refined at t = 0
// by layer. On several ranks, this rank's (mesh::Partition; the forest
// repartitioned after its refinement); a structured deck is refused there
// (std::invalid_argument). Collective.
mesh::Mesh initial_mesh(const io::Deck& deck);

// State on the deck's mesh (initial_mesh):
// each cell takes the background state, overridden by every region whose box
// [min, max) contains its centroid (the last such region wins); or, for a
// Taylor-Green deck, the profile at its centroid; for a Kidder deck, the
// profile at its centroid's radius in x-y; for a radial-profile deck, the
// table's rho, P and radial velocity at its centroid's radius in x-y
// (io::radial_profile_at; throws std::runtime_error outside the table).
// eps = P / ((gamma - 1) rho), except in the cells of the deck's energy
// spike (io::EnergySpike), whose eps holds the spike's energy. Throws
// std::runtime_error if no cell has a node on the spike's line (at its point,
// for a point spike). On several ranks, each rank's cells are set, the
// ghosts take their owners' states, the spike's mass is summed in global
// order, and an error is every rank's (the lowest rank's). Collective.
lagrangian::HydroState initial_state(const io::Deck& deck);

// The deck's energy source (empty for none).
lagrangian::EnergySource energy_source(const io::Deck& deck);

struct RunResult {
  lagrangian::HydroState state;
  double t = 0.0;
  long steps = 0;
  // Second-order steps that failed and were redone at first order (run).
  long first_order_steps = 0;
  // Cells whose velocity reconstruction the entropy limiter set to first
  // order (lagrangian::limit_entropy), summed over every stage of the steps
  // kept (cell-stages; a step redone at first order adds none).
  long entropy_limited = 0;
  // Euler mode, summed over the run (remap::RemapStats): remaps done,
  // substeps included; faces whose second-order correction the FCR cut;
  // cells whose mass and momentum corrections the corrected internal
  // energy's lower bound cut; and cells whose coefficient was zeroed.
  long remap_substeps = 0;
  long remap_limited_faces = 0;
  long remap_energy_limited_cells = 0;
  long remap_zeroed_cells = 0;
  // AMR (io::Amr), summed over the run (amr::RegridStats): regrids that
  // changed the mesh, cells refined, families coarsened, coarsenings refused
  // (tangled), regrids held off non-star cells (amr::RegridStats::held),
  // refined cells remapped at first order, and the preprocessing's remaps.
  long regrids = 0;
  long amr_refined = 0;
  long amr_coarsened = 0;
  long amr_refused = 0;
  long amr_held = 0;
  long amr_first_order = 0;
  long amr_ale_substeps = 0;
  // The most cells after any regrid (the initial mesh's not counted), and
  // the largest relative changes a regrid made to the total mass, momentum
  // (each component, against sum m |V|) and total energy, and to the mesh
  // volume (the v0.4 gate's item 1).
  long amr_max_cells = 0;
  double amr_conservation = 0.0;
  double amr_volume_change = 0.0;
};

// Cells and nodes to trace through a run (hydro_run --probe, --probe-node).
// With an output stream and at least one id, run writes one JSON line per
// probed cell, then per probed node, at step 0 (the initial state, dt = 0) and
// after every step, so the last lines before a failure are the state the
// failing step started from. Cell lines: {"cell", "step", "t", "dt",
// "centroid", "volume", "mass", "density", "velocity", "pressure",
// "internal_energy", "sound_speed"}, computed as in the dump
// (io::write_dump), so the last step's values equal the dump's. Node lines:
// {"node", "step", "t", "dt", "position", "velocity"}, the velocity being the
// V_p the step moved the node with (null at step 0). Probing cells costs one
// more geometry and thermo pass over the mesh per step.
struct Probes {
  std::vector<mesh::Index> cells;
  std::vector<mesh::Index> nodes;
  std::ostream* out = nullptr;
};

// Runs the deck from t = 0 to t_end: dt from timestep::stable_dt (dt^0 =
// min(dt_initial, CFL)), then a step of the deck's scheme
// (lagrangian::scheme_step: first order or predictor-corrector, the latter
// given the previous step's V_p for its limiter), in Euler mode (io::Ale)
// followed by the remap back to the initial mesh, the last step cut to land
// on t_end; with AMR (io::Amr), every stride-th step but one ending on t_end
// followed (in Euler mode after its remap; the regridded mesh is then the one
// remapped back to) by a regrid (amr::regrid) by the deck's flags at the step's end
// (towards the regions' levels, or by its criterion: amr::indicator and
// amr::flags), a line to log for each regrid that refused a coarsening, and
// the cell count on each progress line; likewise a step cut to land on each of deck.dumps' times, where
// the state is written to that dump's path (io::write_dump) and a line to
// log. The growth limit on dt applies to the stable dt, so a cut step does
// not slow the next. A second-order step that throws
// lagrangian::NumericalFailure (tangled mesh, negative internal energy,
// Newton failure), or whose result has a tangled cell or a negative internal
// energy (lagrangian::cell_thermo, before any remap or regrid), is redone at
// first order from the same state with the same dt, with a line to log
// (RunResult::first_order_steps; decisions.md, "Numerical failure policy").
// Writes a progress line every deck.log_every steps and a summary at the end
// to log, with the entropy limiter's cell-stages (RunResult::entropy_limited)
// and the steps redone at first order where there are any. Throws
// std::runtime_error, with the step and time, if a step fails (at first
// order, or redone at first order) or max_steps is reached before t_end.
// Throws std::invalid_argument,
// before the first step, if a probed id is not a cell (node) of the mesh, or
// if an AMR deck is probed (its ids change at each regrid).
//
// On several ranks (Task 40; decisions.md, "MPI ranks keep one rank's
// arithmetic") every rank runs this, collectively: the state is the rank's
// cells and ghosts, each regrid is followed by amr::repartition, and the
// counts in RunResult and the log (cells included) are over all ranks, so
// every rank writes the same log (hydro_run gives the others no stream).
// Every error is thrown on every rank alike. Probes run on one rank only
// (std::invalid_argument, before the first step).
RunResult run(const io::Deck& deck, std::ostream& log, const Probes& probes = {});

}  // namespace hydro::app
