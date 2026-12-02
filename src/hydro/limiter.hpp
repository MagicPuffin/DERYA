#pragma once

#include <vector>

#include "gradients.hpp"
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

// Node neighborhood C(P(c)) of each cell: the cells sharing at least one node
// with c, c included, in increasing order. Boundary cells just have fewer
// (no ghost cells).
std::vector<std::vector<mesh::Index>> node_neighborhoods(const mesh::Mesh& m);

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
                                      const std::vector<CornerValues>& nodal_pressure,
                                      const bc::BoundarySet& bcs);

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

// MM limiter (Georges' thesis, Sec. 2.4, Eqs. 2.32-2.39), the alternative to
// SP-V for 1D and radial flows (Limiter::MM in scheme.hpp). It does not scale
// the cell gradients: it rebuilds them from gradients at the nodes, projected
// on one direction per cell and passed through minmod. See decisions.md,
// "Limiter: MM".

// minmod of thesis Eq. 2.39: 0 if two values differ in sign (or one is 0),
// else the value of smallest magnitude. 0 for no values.
double minmod(const std::vector<double>& values);

// Green-formula gradients on the dual cell of each node p (thesis Eqs.
// 2.32-2.33), one per mesh node:
//   (grad phi)_p = 1/v_p [ -sum_c phi_c n_cp + sum_f S_pf phi_cfp n_pf ],
// the first sum over the cells c at p (n_cp = sum of c's S_pf n_pf at p), the
// second over the domain-boundary faces f at p with their nodal values: P_cfp
// for P, V_p for V (the thesis's "nodal fluxes" in place of ghost cells;
// every face kind, walls included). Our choice for v_p (the thesis's Eq. 2.35
// splits tetrahedra): the corner volumes (x_p - x_c) . n_cp / 3, which sum to
// V_c over a cell's corners and are V_c / 8 on a parallelepiped, where the
// formula is then exact for linear fields. velocity[p][i][j] = dV_i/dx_j.
struct NodeGradients {
  std::vector<Vec3> pressure;
  std::vector<Mat3> velocity;
};
NodeGradients node_gradients(const mesh::Mesh& m,
                             const std::vector<CellFaceVectors>& faces,
                             const std::vector<double>& pressure,
                             const std::vector<double>& vel_x,
                             const std::vector<double>& vel_y,
                             const std::vector<double>& vel_z,
                             const std::vector<CornerValues>& nodal_pressure,
                             const std::vector<Vec3>& node_velocity);

// The MM-limited cell gradients (thesis Eqs. 2.36-2.38), to be used with
// factors chi = 1: with xi_c the direction of the cell's Green pressure
// gradient (cell.pressure, cell_gradients), or e_r = x_c / |x_c| where that
// is zero (e_x at the origin),
//   (grad P)_c = minmod_p((grad P)_p . xi_c) xi_c,
//   (grad V)_c = minmod_p(xi_c . (grad V)_p xi_c) xi_c (x) xi_c,
// over c's nodes p, the nodal gradients from node_gradients.
CellGradients mm_gradients(const mesh::Mesh& m, const std::vector<CellFaceVectors>& faces,
                           const std::vector<double>& pressure,
                           const std::vector<double>& vel_x,
                           const std::vector<double>& vel_y,
                           const std::vector<double>& vel_z, const CellGradients& cell,
                           const std::vector<CornerValues>& nodal_pressure,
                           const std::vector<Vec3>& node_velocity);

}  // namespace hydro::lagrangian
