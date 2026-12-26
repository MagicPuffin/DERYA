#pragma once

#include <array>
#include <functional>
#include <vector>

#include "bc.hpp"
#include "eos.hpp"
#include "hydro.hpp"
#include "limiter.hpp"

namespace hydro::lagrangian {

// Second-order step in time and space (Colaïtis, Guisset & Breil, SSRN
// 5167115, Sec. 2.3; Georges' thesis, Sec. 2.6.1, Eqs. 2.42-2.49) and the
// choice between it and the first-order step. See decisions.md,
// "Second-order extension".

// Slope limiter of the second-order reconstruction: SP-V (limiter.hpp), SP-V
// with one velocity factor along V_c and another across it
// (split_velocity_limiters, our choice, Task 40c), or none (unlimited
// gradients, for convergence tests on smooth flows).
enum class Limiter { SpV, SpVSplit, None };

struct Scheme {
  int order = 1;  // 1: lagrangian_step; 2: predictor_corrector_step
  Limiter limiter = Limiter::SpV;  // order 2 only
};

// Prescribed energy source: power per unit volume S(x), added to the total
// energy equation, m_c dE_c/dt = -sum_p F_cp . V_p + V_c S(x_c), with x_c the
// node average (cell_centers). Taylor-Green needs one to stay stationary
// (thesis Eq. 3.6, Appendix B). Empty: no source. It is called from OpenMP
// threads at once (source_power's loop), so it must be safe to call
// concurrently and must not throw.
using EnergySource = std::function<double(const Vec3& x)>;

// The StepTopology (hydro.hpp) of a run with this scheme on this mesh: the
// node corners, and the SP-V limiters' stencils at order 2 with SP-V or its
// split. The functions below take it as built here.
StepTopology step_topology(const mesh::Mesh& m, const Scheme& scheme);

// What a step changes in a HydroState: the node positions and the cells'
// velocities and total energies (not the masses, nor the connectivity).
// Saved where a step must start again from s^n: the corrector, and the
// driver's first-order retry of a failed step.
struct MovingParts {
  std::vector<double> node_x, node_y, node_z;
  std::vector<double> vel_x, vel_y, vel_z, total_energy;
};
MovingParts moving_parts(const HydroState& s);
void restore(HydroState& s, MovingParts&& p);

// V_c S(x_c) per cell at the current geometry.
std::vector<double> source_power(const HydroState& s,
                                 const FaceVectors& faces,
                                 const EnergySource& source);

// Forward Euler on the source alone: E_c += dt power_c / m_c.
void apply_source(HydroState& s, const std::vector<double>& power, double dt);

// The entropy limiter of a second-order stage (decisions.md, "Second-order
// extension"; the criterion is ours): given the stage's corner values and
// its second-order nodal solve (node_velocity, and impedance at it), every
// cell whose entropy production outweighs its pdV power, D_c < -|W_c|
// (cell_energy_rate), gets chi_c(V) = 0: its corner velocities become V_c
// (its corner pressures are kept), and the nodal solve and the impedances
// are redone, until no cell is added. A cell so limited has D_c >= 0
// whatever its nodes do, and is never added twice, so it ends. boundary as
// nodal_boundary for the stage, topology as in nodal_velocities. Returns
// the number of cells limited; at 0 nothing is changed. Each cell's rates
// are sums in its face-corner order, so the result is the same at any
// thread count.
long limit_entropy(const HydroState& s, const FaceVectors& faces, const CellThermo& thermo,
                   const NodalBoundary& boundary, CornerState& corners,
                   std::vector<Vec3>& node_velocity, FaceCornerValues& impedance,
                   const StepTopology* topology = nullptr);

// Nodal velocities V_p and corner forces F_cp (per corner, mesh::Mesh) of
// one second-order stage at the state s: a first-order nodal solve, Green
// gradients from its P_cfp and V_p, the limiter, the second-order nodal
// solve on the reconstructed corner values, with SP-V or its split the
// entropy limiter (limit_entropy; entropy_limited counts its cells; with the
// split it sets both velocity factors to 0), and the corner forces
// with Z at the converged V_p (so they balance at every node), and the
// source power at the stage's geometry (empty without a source). bcs are
// the boundaries at the stage's time (bc::at_time). previous_velocity is the
// previous step's mean V_p, one per mesh node, an SP-V velocity control at
// the nodes of Pressure faces next to the first-order V_p
// (velocity_limiters); empty on the first step. topology is the run's
// StepTopology (hydro.hpp); if null, what the stage needs is built here.
struct StageFluxes {
  std::vector<Vec3> node_velocity;
  CornerVectors forces;
  std::vector<double> source_power;
  long entropy_limited = 0;
};
StageFluxes second_order_fluxes(const HydroState& s, const bc::BoundarySet& bcs,
                                const eos::EOS& eos, Limiter limiter,
                                const EnergySource& source = {},
                                const std::vector<Vec3>& previous_velocity = {},
                                const StepTopology* topology = nullptr);

// One predictor-corrector step of size dt from time t (thesis Eqs. 2.42-2.49,
// alpha = 1): the predictor is a forward-Euler step with the fluxes of s^n,
// F(t^n, U^n), to s^(1); the corrector moves the nodes of s^n by dt (V_p^n +
// V_p^(1)) / 2 and updates its cells with the mean of the two stages' fluxes,
// the second being F(t^n + dt, U^(1)): boundary pressure laws are evaluated at
// t in the predictor and at t + dt in the corrector stage. A source enters
// each stage like the fluxes: V_c S(x_c) at s^n in the predictor, the mean of
// s^n's and s^(1)'s in the corrector. Both stages take previous_velocity
// (the previous step's return value, empty on the first step) to their
// limiters. Returns the mean nodal velocity (for the timestep controller's
// volume criterion, and the next step's previous_velocity). If a stage throws,
// s is left at s^n or s^(1). topology as in second_order_fluxes, built once
// for both stages if null. If entropy_limited is given, the two stages'
// StageFluxes::entropy_limited are added to it (nothing if a stage throws).
std::vector<Vec3> predictor_corrector_step(HydroState& s, const bc::BoundarySet& bcs,
                                           const eos::EOS& eos, double t, double dt,
                                           Limiter limiter,
                                           const EnergySource& source = {},
                                           const std::vector<Vec3>& previous_velocity = {},
                                           const StepTopology* topology = nullptr,
                                           long* entropy_limited = nullptr);

// One step of the given scheme from time t: lagrangian_step at order 1 (the
// boundaries at t, the source, if any, at t^n's geometry, forward Euler),
// predictor_corrector_step at order 2 (previous_velocity and entropy_limited
// used there only). topology as in second_order_fluxes, for either order.
std::vector<Vec3> scheme_step(HydroState& s, const bc::BoundarySet& bcs,
                              const eos::EOS& eos, double t, double dt,
                              const Scheme& scheme, const EnergySource& source = {},
                              const std::vector<Vec3>& previous_velocity = {},
                              const StepTopology* topology = nullptr,
                              long* entropy_limited = nullptr);

}  // namespace hydro::lagrangian
