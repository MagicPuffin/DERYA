#pragma once

#include <vector>

#include "hydro.hpp"

namespace hydro::lagrangian {

// SP-V slope limiter of the second-order extension (Colaïtis, Guisset &
// Breil, SSRN 5167115, Sec. 2.3, Eqs. 7-8). The limited gradients are
// chi_c (grad psi)_c, one factor chi_c in [0, 1] per cell and variable. See
// decisions.md, "Second-order extension".

// Barth-Jespersen function BJ({a_i}; {b_j}; d) of Eq. 8: the min over j of
//   gamma_j = min((max_i a_i - d) / (b_j - d), 1)  if b_j > d,
//   gamma_j = min((min_i a_i - d) / (b_j - d), 1)  if b_j < d,
//   gamma_j = 1                                     if b_j = d,
// the largest factor keeping every extrapolated value b_j within the range of
// the control values a_i. In [0, 1] when d lies in that range (the SP-V
// controls include the cell's own value); 1 for no extrapolated values. The
// preprint prints max(., 1) in the b_j < d branch, which would never limit;
// min is the standard Barth-Jespersen form and what is meant.
double barth_jespersen(const std::vector<double>& controls,
                       const std::vector<double>& extrapolated, double reference);

// Node neighborhood C(P(c)) of each cell (NodeNeighborhoods, hydro.hpp).
NodeNeighborhoods node_neighborhoods(const mesh::Mesh& m);

// chi_c(P) of Eq. 7: Barth-Jespersen with the P_c' of C(P(c)) as controls,
// the extrapolations P_c + (grad P)_c . (x_p - x_c) at c's own nodes, and
// reference P_c. x_c = cell_centers.
std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient);
// With boundary values (the scheme's form, decisions.md, "Limiter: SP-V"):
// the controls of a cell with faces on a Pressure boundary of bcs also
// include nodal_pressure (P_cfp, as cell_gradients takes them) on each of
// those faces, the values the gradient was built from where there is no
// neighbour to bound it. Other faces' values are not used: on every
// boundary type, the slab's z walls made every cell of a 2D run a boundary
// cell, and Sedov at 60 got worse (Task 23b).
std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const FaceCornerValues& nodal_pressure,
                                      const bc::BoundarySet& bcs);
// The same over a given node_neighborhoods(m).
std::vector<double> pressure_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& pressure,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const FaceCornerValues& nodal_pressure,
                                      const bc::BoundarySet& bcs,
                                      const NodeNeighborhoods& neighborhoods);

// chi_c(V) of Eq. 7: the same on velocities projected onto u_c = V_c / |V_c|,
// i.e. controls V_c' . u_c, extrapolations (V_c + (grad V)_c (x_p - x_c)) .
// u_c, reference V_c . u_c = |V_c|. Where V_c = 0, u_c is the
// pressure-gradient direction, or e_x if that is zero too (our choice, the
// thesis SP rule). V_c counts as zero at or below 1e-2 of the largest |V_c'|
// over C(P(c)): the direction of a near-rest V_c (round-off, or the precursor
// ahead of a wave) is arbitrary, mirror cells of a 1D flow would get
// different factors, and a V_c across the incoming gradient would leave it
// unlimited. velocity_gradient[c][i][j] = dV_i/dx_j, as cell_gradients.
std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient);
// With boundary values: the controls also include V_p' . u_c at the nodes of
// each of c's Pressure-boundary faces (node_velocity, one per mesh node, as
// cell_gradients takes it), and there too previous_velocity . u_c when it is
// given (the previous step's mean V_p, one per mesh node; empty: none, the
// first step). The first-order V_p at a pressure boundary moves with the
// half-cell jump P_c - P*, not the flow, and at Kidder's inner face lies on
// the wrong side of V_c; the previous step's V_p followed the flow (Task
// 23d, decisions.md, "Limiter: SP-V"). The near-rest test still uses the
// cells only.
std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const std::vector<Vec3>& node_velocity,
                                      const bc::BoundarySet& bcs,
                                      const std::vector<Vec3>& previous_velocity = {});
// The same over a given node_neighborhoods(m).
std::vector<double> velocity_limiters(const mesh::Mesh& m,
                                      const std::vector<double>& vel_x,
                                      const std::vector<double>& vel_y,
                                      const std::vector<double>& vel_z,
                                      const std::vector<Mat3>& velocity_gradient,
                                      const std::vector<Vec3>& pressure_gradient,
                                      const std::vector<Vec3>& node_velocity,
                                      const bc::BoundarySet& bcs,
                                      const std::vector<Vec3>& previous_velocity,
                                      const NodeNeighborhoods& neighborhoods);

// The split velocity limiter (scheme.limiter "sp-v-split"; our choice,
// decisions.md, "Limiter: SP-V split"). Eq. 7 scales the whole velocity
// gradient by chi_c(V), its part across u_c too, which the projected controls
// do not bound: at a cell that is the fastest of its stencil chi_c(V) is the
// round-off of its column over the projected jump (Task 40c). Here each part
// of the gradient has its own factor, bounded by its own controls:
//   along: chi_c(V) of velocity_limiters, on u_c u_c^T (grad V)_c;
//   across: the largest in [0, 1] keeping |(I - u_c u_c^T)(grad V)_c (x_p -
//     x_c)| at c's nodes within the largest |V' - (V' . u_c) u_c| over the
//     same controls V' (the cells of C(P(c)), and the node velocities of c's
//     Pressure faces as velocity_limiters takes them);
//   direction: u_c, the one velocity_limiters projects on.
// A limited corner value then moves by round-off when its inputs do, and a
// 1D flow keeps SP-V's limited gradient to round-off (its part across u_c is
// round-off).
struct SplitVelocityLimiters {
  std::vector<double> along;
  std::vector<double> across;
  std::vector<Vec3> direction;
};
SplitVelocityLimiters split_velocity_limiters(const mesh::Mesh& m,
                                              const std::vector<double>& vel_x,
                                              const std::vector<double>& vel_y,
                                              const std::vector<double>& vel_z,
                                              const std::vector<Mat3>& velocity_gradient,
                                              const std::vector<Vec3>& pressure_gradient);
// With boundary values and a given node_neighborhoods(m), as velocity_limiters.
SplitVelocityLimiters split_velocity_limiters(const mesh::Mesh& m,
                                              const std::vector<double>& vel_x,
                                              const std::vector<double>& vel_y,
                                              const std::vector<double>& vel_z,
                                              const std::vector<Mat3>& velocity_gradient,
                                              const std::vector<Vec3>& pressure_gradient,
                                              const std::vector<Vec3>& node_velocity,
                                              const bc::BoundarySet& bcs,
                                              const std::vector<Vec3>& previous_velocity,
                                              const NodeNeighborhoods& neighborhoods);

}  // namespace hydro::lagrangian
