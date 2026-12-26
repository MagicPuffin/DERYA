#pragma once

#include <vector>

#include "hydro.hpp"
#include "limiter.hpp"

namespace hydro::lagrangian {

// Cell gradients of the second-order extension (Colaïtis, Guisset & Breil,
// SSRN 5167115, Sec. 2.3, Eq. 6; Georges' thesis, Eqs. 2.3, 2.14-2.15). See
// decisions.md, "Second-order extension".

// Reconstruction point x_c of each cell: the mean of its nodes (thesis Eq.
// 2.3), not the volume centroid.
std::vector<Vec3> cell_centers(const mesh::Mesh& m);

// Green-formula gradients per cell, from given nodal values:
//   (grad P)_c = 1/V_c sum_p sum_f S_pf P_cfp n_pf,
//   (grad V)_c = 1/V_c sum_p sum_f S_pf V_p (x) n_pf,
// with velocity[c][i][j] = dV_i/dx_j. The sums run over every face of the
// cell, boundary faces included, so the nodal values carry the boundary
// conditions. Both are exact for fields linear in x sampled at the nodes,
// on any mesh (thesis Appendix A.2). The nodal values are those of a
// first-order solve: nodal_pressures and nodal_velocities.
struct CellGradients {
  std::vector<Vec3> pressure;
  std::vector<Mat3> velocity;
};
CellGradients cell_gradients(const mesh::Mesh& m,
                             const FaceVectors& faces,
                             const FaceCornerValues& nodal_pressure,
                             const std::vector<Vec3>& node_velocity);

// Limited reconstruction at the cell's nodes (thesis Eq. 2.1, with the SP-V
// factors of limiter.hpp):
//   P~_c(x_p) = P_c + chi_c(P) (grad P)_c . (x_p - x_c),
//   V~_c(x_p) = V_c + chi_c(V) (grad V)_c (x_p - x_c),
// x_c = cell_centers, for the second-order nodal solve and corner forces.
// Zero gradients or factors give exactly first_order_corners.
CornerState reconstructed_corners(const HydroState& s, const CellThermo& thermo,
                                  const CellGradients& gradients,
                                  const std::vector<double>& pressure_limiter,
                                  const std::vector<double>& velocity_limiter);
// The same with the split velocity limiter (split_velocity_limiters,
// limiter.hpp): with dV = (grad V)_c (x_p - x_c) and u = u_c,
//   V~_c(x_p) = V_c + along_c (dV . u) u + across_c (dV - (dV . u) u).
CornerState reconstructed_corners(const HydroState& s, const CellThermo& thermo,
                                  const CellGradients& gradients,
                                  const std::vector<double>& pressure_limiter,
                                  const SplitVelocityLimiters& velocity_limiter);

}  // namespace hydro::lagrangian
