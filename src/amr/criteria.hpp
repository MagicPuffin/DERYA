#pragma once

#include <vector>

#include "bc.hpp"
#include "eos.hpp"
#include "hydro.hpp"

namespace hydro::amr {

// Refinement and coarsening criteria (Colaïtis, Guisset & Breil, SSRN
// 5167115, Sec. 5.3, with one material), and the flags they give with the
// buffer of Sec. 6.1. See decisions.md, "AMR criteria".

// Adiff (Eqs. 29-30): the RMS of the differences between a cell's values and
// those of C(P(c)). Ao2 (Eqs. 31-32): the RMS of the residuals of the cell's
// second-order reconstruction at the centroids of C(P(c)).
enum class Criterion { Adiff, Ao2 };

// Each cell's metric mu_c, and whether the flow moves around it (Eq. 27's
// max over C(P(c)) of |V_c'| / a_c' > 1e-6). Per quantity phi of a cell c,
// with the sum and card over C(P(c)) (c included, a zero term):
//   A_c = sqrt(sum r_c'^2 / card(C(P(c)))) / D_c,
// for the density and pressure r_c' = phi_c' - phi_c (Adiff) or phi_c' -
// phi_c - (x_c' - x_c) . grad phi_c (Ao2: phi_c' against c's reconstruction
// at x_c'; Eq. 31 as printed adds the gradient term, which would give twice
// the difference on a linear field, where Sec. 5.3.3 says Ao2 is zero "by
// definition"), D_c = phi_c (the paper's
// max(phi_ref, phi_c) with phi_ref = 0: our choice). For the velocity the
// same vector residuals, projected on u_c = V_c / |V_c|, D_c = max(a_c,
// |V_c|) (phi_ref the cell's sound speed: our choice). Where V_c is near rest
// (|V_c| at most 1e-2 of the largest |V_c'| over C(P(c)), the SP-V limiter's
// rule) its direction is round-off, and the residual's norm is taken in
// place of the projection. A zero residual sum gives A_c = 0 whatever D_c;
// a non-zero one over D_c = 0 (a cold gas at rest) gives infinity.
//   mu_diff = sqrt(A_P^2 + A_rho^2 + A_V^2)                      (Eq. 30)
//   mu_o2 = sqrt(A_rho(amr)^2 + max(A_P(amr)^2 + A_V(amr)^2,
//                                   A_P(hyd)^2 + A_V(hyd)^2))     (Eq. 32)
// Gradients (Ao2): "amr", the remap's least-squares gradients
// (remap::least_squares_gradients, ghost images at walls) about the volume
// centroids (remap::cell_geometry), x_c those centroids; "hyd", the hydro's
// Green gradients (lagrangian::cell_gradients) from a first-order nodal
// solve at s with bcs (as the second-order step builds them), x_c the node
// averages (lagrangian::cell_centers). Neither is limited (our choice): the
// criterion measures how far the field is from linear, as Sec. 5.3.3's
// scaling argument does. bcs are the boundaries at the state's time
// (bc::at_time). topology as in lagrangian::nodal_velocities (null: built).
struct Indicator {
  std::vector<double> metric;
  std::vector<bool> moving;
};
Indicator indicator(const lagrangian::HydroState& s, const bc::BoundarySet& bcs,
                    const eos::EOS& eos, Criterion criterion,
                    const lagrangian::NodeNeighborhoods& neighborhoods,
                    const lagrangian::StepTopology* topology = nullptr);

// Flags for Forest::adapt from an Indicator (Eqs. 27-28 and Sec. 6.1):
// a cell asks for refinement when metric > threshold and it is moving; it
// and the cells within `buffer` node neighborhoods of it (C(P(c)), applied
// buffer times) are refined (+1) if below max_level, else kept (0); any
// other cell with metric < coarsen_ratio threshold is coarsened (-1) if
// above level 0 (Forest::adapt coarsens only whole families), else kept.
// With a partitioned mesh (mesh::Partition), whose ghosts' metrics are not
// theirs (C(P(c)) reaches beyond the rank), each ghost's request takes its
// owner's before each buffer layer: the flags of this rank's cells are
// then those of one rank, a ghost's are not. Collective then.
struct FlagParams {
  double threshold = 0.0;
  double coarsen_ratio = 0.2;  // eps_T
  int max_level = 0;
  int buffer = 1;
};
std::vector<int> flags(const Indicator& indicator, const std::vector<int>& level,
                       const lagrangian::NodeNeighborhoods& neighborhoods,
                       const FlagParams& params, const mesh::Mesh* mesh = nullptr);

}  // namespace hydro::amr
