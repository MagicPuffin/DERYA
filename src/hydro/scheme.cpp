#include "scheme.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "gradients.hpp"
#include "limiter.hpp"
#include "sync.hpp"

namespace hydro::lagrangian {

StepTopology step_topology(const mesh::Mesh& m, const Scheme& scheme) {
  StepTopology topology;
  topology.corners = mesh::node_corners(m);
  if (scheme.order == 2 && scheme.limiter != Limiter::None) {
    topology.neighborhoods = node_neighborhoods(m);
  }
  return topology;
}

MovingParts moving_parts(const HydroState& s) {
  return {s.mesh.node_x, s.mesh.node_y, s.mesh.node_z,
          s.vel_x,       s.vel_y,       s.vel_z,       s.total_energy};
}

void restore(HydroState& s, MovingParts&& p) {
  s.mesh.node_x = std::move(p.node_x);
  s.mesh.node_y = std::move(p.node_y);
  s.mesh.node_z = std::move(p.node_z);
  s.vel_x = std::move(p.vel_x);
  s.vel_y = std::move(p.vel_y);
  s.vel_z = std::move(p.vel_z);
  s.total_energy = std::move(p.total_energy);
}

std::vector<double> source_power(const HydroState& s,
                                 const FaceVectors& faces,
                                 const EnergySource& source) {
  const mesh::Mesh& m = s.mesh;
  const auto centers = cell_centers(m);
  std::vector<double> power(m.num_cells());
#pragma omp parallel for schedule(static)
  for (mesh::Index c = 0; c < m.num_cells(); ++c) {
    power[c] = cell_volume(m, c, faces) * source(centers[c]);
  }
  return power;
}

void apply_source(HydroState& s, const std::vector<double>& power, double dt) {
#pragma omp parallel for schedule(static)
  for (std::size_t c = 0; c < power.size(); ++c) {
    s.total_energy[c] += dt * power[c] / s.mass[c];
  }
}

long limit_entropy(const HydroState& s, const FaceVectors& faces, const CellThermo& thermo,
                   const NodalBoundary& boundary, CornerState& corners,
                   std::vector<Vec3>& node_velocity, FaceCornerValues& impedance,
                   const StepTopology* topology) {
  const mesh::Mesh& m = s.mesh;
  const mesh::Interval owned = m.owned_cells();
  long limited = 0;
  for (;;) {
    // A cell reads and writes only its own corners, so the cells are
    // independent; a cell already at chi_c(V) = 0 has D_c >= 0 and is not
    // added again. A ghost's rate is its owner's (its corner values, its
    // nodes' V_p and its impedances are), so it is limited on every rank
    // alike; only this rank's cells are counted, over all ranks.
    long added = 0;
#pragma omp parallel for schedule(static) reduction(+ : added)
    for (mesh::Index c = 0; c < m.num_cells(); ++c) {
      const EnergyRate rate = cell_energy_rate(s, c, faces, corners, impedance, node_velocity);
      if (!(rate.production < -std::abs(rate.work))) continue;
      const Vec3 v = {s.vel_x[c], s.vel_y[c], s.vel_z[c]};
      for (const mesh::Index g : m.corners(c)) corners.velocity[g] = v;
      if (c >= owned.first && c < owned.last) ++added;
    }
    added = mesh::global_sum(m, added);
    if (added == 0) return limited;
    limited += added;
    node_velocity = nodal_velocities(s, faces, thermo, corners, boundary, topology);
    impedance = corner_impedances(s, faces, thermo, corners, node_velocity);
  }
}

StageFluxes second_order_fluxes(const HydroState& s, const bc::BoundarySet& bcs,
                                const eos::EOS& eos, Limiter limiter,
                                const EnergySource& source,
                                const std::vector<Vec3>& previous_velocity,
                                const StepTopology* topology) {
  const mesh::Mesh& m = s.mesh;
  StepTopology own;
  if (!topology) {
    own = step_topology(m, Scheme{2, limiter});
    topology = &own;
  }
  const auto faces = cell_face_vectors(m);
  const CellThermo thermo = cell_thermo(s, faces, eos);

  const NodalBoundary boundary = nodal_boundary(m, bcs, thermo);

  // Gradients from a first-order solve at the same state (decisions.md),
  // scoped so that their arrays are freed before the second solve.
  CornerState corners;
  {
    const auto V1 = nodal_velocities(s, faces, thermo, first_order_corners(s, thermo),
                                     boundary, topology);
    const auto P1 =
        nodal_pressures(s, faces, thermo, corner_impedances(s, faces, thermo, V1), V1);
    const CellGradients g = cell_gradients(m, faces, P1, V1);

    std::vector<double> chi_P(m.num_cells(), 1.0);
    if (limiter == Limiter::SpVSplit) {
      const NodeNeighborhoods& nbr = topology->neighborhoods;
      chi_P = pressure_limiters(m, thermo.pressure, g.pressure, P1, bcs, nbr);
      SplitVelocityLimiters chi_V = split_velocity_limiters(
          m, s.vel_x, s.vel_y, s.vel_z, g.velocity, g.pressure, V1, bcs, previous_velocity, nbr);
      // A ghost's factors and direction are its owner's, as with SP-V below.
      if (m.partition) {
        std::vector<std::array<double, 6>> chi(m.num_cells());
        for (mesh::Index c = 0; c < m.num_cells(); ++c) {
          const Vec3& u = chi_V.direction[c];
          chi[c] = {chi_P[c], chi_V.along[c], chi_V.across[c], u[0], u[1], u[2]};
        }
        mesh::sync_ghost_cells(m, chi);
        for (mesh::Index c = 0; c < m.num_cells(); ++c) {
          chi_P[c] = chi[c][0];
          chi_V.along[c] = chi[c][1];
          chi_V.across[c] = chi[c][2];
          chi_V.direction[c] = {chi[c][3], chi[c][4], chi[c][5]};
        }
      }
      corners = reconstructed_corners(s, thermo, g, chi_P, chi_V);
    } else {
      std::vector<double> chi_V(m.num_cells(), 1.0);
      if (limiter == Limiter::SpV) {
        const NodeNeighborhoods& nbr = topology->neighborhoods;
        chi_P = pressure_limiters(m, thermo.pressure, g.pressure, P1, bcs, nbr);
        chi_V = velocity_limiters(m, s.vel_x, s.vel_y, s.vel_z, g.velocity, g.pressure, V1, bcs,
                                  previous_velocity, nbr);
        // A ghost's C(P(c)) reaches beyond this rank's cells: its factors are
        // its owner's (its gradients, from the synced V_p, are already).
        if (m.partition) {
          std::vector<std::array<double, 2>> chi(m.num_cells());
          for (mesh::Index c = 0; c < m.num_cells(); ++c) chi[c] = {chi_P[c], chi_V[c]};
          mesh::sync_ghost_cells(m, chi);
          for (mesh::Index c = 0; c < m.num_cells(); ++c) {
            chi_P[c] = chi[c][0];
            chi_V[c] = chi[c][1];
          }
        }
      }
      corners = reconstructed_corners(s, thermo, g, chi_P, chi_V);
    }
  }

  StageFluxes result;
  result.node_velocity = nodal_velocities(s, faces, thermo, corners, boundary, topology);
  auto Z = corner_impedances(s, faces, thermo, corners, result.node_velocity);
  if (limiter != Limiter::None) {
    result.entropy_limited =
        limit_entropy(s, faces, thermo, boundary, corners, result.node_velocity, Z, topology);
  }
  result.forces = corner_forces(s, faces, corners, Z, result.node_velocity);
  if (source) result.source_power = source_power(s, faces, source);
  return result;
}

std::vector<Vec3> predictor_corrector_step(HydroState& s, const bc::BoundarySet& bcs,
                                           const eos::EOS& eos, double t, double dt,
                                           Limiter limiter,
                                           const EnergySource& source,
                                           const std::vector<Vec3>& previous_velocity,
                                           const StepTopology* topology,
                                           long* entropy_limited) {
  StepTopology own;
  if (!topology) {
    own = step_topology(s.mesh, Scheme{2, limiter});
    topology = &own;
  }
  // Predictor (Eqs. 2.45-2.46): forward Euler to s^(1), F(t^n, U^n). s
  // itself becomes s^(1), its moving parts kept to be restored (a copy of the
  // whole state would copy the mesh connectivity too).
  const StageFluxes stage0 =
      second_order_fluxes(s, bc::at_time(bcs, t), eos, limiter, source, previous_velocity,
                          topology);
  MovingParts saved = moving_parts(s);
  update_cells(s, stage0.forces, stage0.node_velocity, dt);
  apply_source(s, stage0.source_power, dt);
  move_nodes(s.mesh, stage0.node_velocity, dt);

  // Corrector (Eqs. 2.47-2.49): from s^n, each stage's fluxes over dt / 2, the
  // second F(t^n + dt, U^(1)) (Eq. 2.42).
  const StageFluxes stage1 =
      second_order_fluxes(s, bc::at_time(bcs, t + dt), eos, limiter, source,
                          previous_velocity, topology);
  restore(s, std::move(saved));
  const double half = 0.5 * dt;
  update_cells(s, stage0.forces, stage0.node_velocity, half);
  update_cells(s, stage1.forces, stage1.node_velocity, half);
  apply_source(s, stage0.source_power, half);
  apply_source(s, stage1.source_power, half);
  move_nodes(s.mesh, stage0.node_velocity, half);
  move_nodes(s.mesh, stage1.node_velocity, half);

  std::vector<Vec3> mean(stage0.node_velocity.size());
#pragma omp parallel for schedule(static)
  for (std::size_t p = 0; p < mean.size(); ++p) {
    for (int d = 0; d < 3; ++d) {
      mean[p][d] = 0.5 * (stage0.node_velocity[p][d] + stage1.node_velocity[p][d]);
    }
  }
  if (entropy_limited) *entropy_limited += stage0.entropy_limited + stage1.entropy_limited;
  return mean;
}

std::vector<Vec3> scheme_step(HydroState& s, const bc::BoundarySet& bcs,
                              const eos::EOS& eos, double t, double dt,
                              const Scheme& scheme, const EnergySource& source,
                              const std::vector<Vec3>& previous_velocity,
                              const StepTopology* topology, long* entropy_limited) {
  switch (scheme.order) {
    case 1: {
      const bc::BoundarySet now = bc::at_time(bcs, t);
      if (!source) return lagrangian_step(s, now, eos, dt, topology);
      const auto power = source_power(s, cell_face_vectors(s.mesh), source);
      auto V = lagrangian_step(s, now, eos, dt, topology);
      apply_source(s, power, dt);
      return V;
    }
    case 2:
      return predictor_corrector_step(s, bcs, eos, t, dt, scheme.limiter, source,
                                      previous_velocity, topology, entropy_limited);
    default:
      throw std::invalid_argument("scheme_step: order must be 1 or 2, not " +
                                  std::to_string(scheme.order));
  }
}

}  // namespace hydro::lagrangian
