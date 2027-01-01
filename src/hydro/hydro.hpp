#pragma once

#include <array>
#include <stdexcept>
#include <vector>

#include "bc.hpp"
#include "eos.hpp"
#include "mesh.hpp"
#include "walls.hpp"

namespace hydro::lagrangian {

using mesh::Vec3;
using bc::Mat3;

// First-order cell-centered Lagrangian step (EUCCLHYD; Colaïtis, Guisset &
// Breil, SSRN 5167115, Sec. 2.2, after Georges, Breil & Maire [29]).

// Outward nodal face area vectors S_pf n_pf (Eq. 5) of every cell, one per
// face corner e (mesh::Mesh): entry e belongs to corner cell_face_corners[e],
// node cell_nodes[cell_face_corners[e]], on the cell's face that e is on.
using FaceVectors = std::vector<Vec3>;

// FaceVectors of every cell, from the current node positions.
FaceVectors cell_face_vectors(const mesh::Mesh& m);

// Corner area vectors n_cp = sum_{f in F(c,p)} S_pf n_pf of cell c, per local
// corner (cell_nodes_of order), into n, which has room for the cell's corners
// (at most mesh::kMaxCellNodes). By the GCL they are dV_c/dx_p, and they sum
// to zero.
void corner_vectors(const mesh::Mesh& m, mesh::Index c, const FaceVectors& faces, Vec3* n);
// The same, returned (allocates; for tests).
std::vector<Vec3> corner_vectors(const mesh::Mesh& m, mesh::Index c, const FaceVectors& faces);

// Volume of cell c, V_c = 1/3 sum_p x_p . n_cp (exact for the face-split cell,
// V_c being cubic in the node positions with gradient n_cp).
double cell_volume(const mesh::Mesh& m, mesh::Index c, const FaceVectors& faces);

// Hydro state: the (moving) mesh plus mass-averaged cell quantities. m_c is
// constant in the Lagrangian step; E_c is the specific total energy.
struct HydroState {
  mesh::Mesh mesh;
  std::vector<double> mass;
  std::vector<double> vel_x;
  std::vector<double> vel_y;
  std::vector<double> vel_z;
  std::vector<double> total_energy;
};

// Overwrites each ghost cell's mass, velocity and total energy with its
// owner's (mesh::Partition): after an update a ghost cannot do itself (the
// remap's, whose external faces it does not see). Nothing on one rank.
// Collective.
void sync_ghost_state(HydroState& s);

// State with the given per-cell density, velocity and specific internal
// energy: m_c = rho_c V_c, E_c = eps_c + |V_c|^2 / 2.
HydroState make_state(mesh::Mesh m, const std::vector<double>& density,
                      const std::vector<double>& vel_x,
                      const std::vector<double>& vel_y,
                      const std::vector<double>& vel_z,
                      const std::vector<double>& internal_energy);

// Node neighborhood C(P(c)) of each cell: the cells sharing at least one node
// with c, c included, in increasing order. Boundary cells just have fewer
// (no ghost cells). Fixed by the mesh topology, so a run builds it once and
// hands it to the limiters; stored flat, C(P(c)) being
// cells[offset[c] .. offset[c + 1]).
struct NodeNeighborhoods {
  std::vector<mesh::Index> offset;
  std::vector<mesh::Index> cells;

  struct Range {
    const mesh::Index* first;
    const mesh::Index* last;
    const mesh::Index* begin() const { return first; }
    const mesh::Index* end() const { return last; }
    std::size_t size() const { return static_cast<std::size_t>(last - first); }
  };
  // C(P(c)).
  Range operator[](mesh::Index c) const {
    return {cells.data() + offset[c], cells.data() + offset[c + 1]};
  }
  // Number of cells.
  std::size_t size() const { return offset.empty() ? 0 : offset.size() - 1; }
};

// What a step needs from the mesh topology, fixed for a run: the SP-V
// limiters' stencils (node_neighborhoods, limiter.hpp) and the Symmetry
// walls they are mirrored across (bc::find_walls), both empty without SP-V,
// and the corners at each node (mesh::node_corners), over which the nodal
// solve sums per node. The driver builds it once; the functions taking a
// null StepTopology* build what they need themselves.
struct StepTopology {
  NodeNeighborhoods neighborhoods;
  bc::Walls walls;
  mesh::NodeCorners corners;
};

// What the step throws when its numbers fail: a tangled cell or a negative
// internal energy (cell_thermo), or a nodal solve that does not converge
// (nodal_velocities). Other errors in a step, such as a boundary law outside
// its domain, are plain std::runtime_error. The driver redoes a second-order
// step that throws this at first order (decisions.md, "Numerical failure
// policy").
struct NumericalFailure : std::runtime_error {
  using std::runtime_error::runtime_error;
};

// Cell thermodynamics at the current geometry: rho_c = m_c / V_c, and P_c,
// a_c and the shock coefficient Gamma_c from the EOS, at eps_c = E_c -
// |V_c|^2/2. Throws NumericalFailure on a cell with non-positive volume (a
// tangled mesh) or a negative eps_c beyond round-off (1e-13 of the larger of
// the cell's kinetic energy and the largest |E_c| of the mesh), which is
// clamped to 0. On several ranks (mesh::Partition) the largest |E_c| is over
// all of them, and every rank throws, for the lowest failing cell over all
// ranks, its global index in the message: collective.
struct CellThermo {
  std::vector<double> density;
  std::vector<double> pressure;
  std::vector<double> sound_speed;
  std::vector<double> shock_coefficient;
};
CellThermo cell_thermo(const HydroState& s,
                       const FaceVectors& faces,
                       const eos::EOS& eos);

// One value per face corner of every cell, indexed like FaceVectors.
using FaceCornerValues = std::vector<double>;

// One vector per corner g of every cell (mesh::Mesh).
using CornerVectors = std::vector<Vec3>;

// The cell's pressure and velocity as seen from each of its corners, one per
// corner g (mesh::Mesh): P_c and V_c at first order, the
// reconstructions P~_c(x_p) and V~_c(x_p) at second order (thesis Eqs.
// 2.43-2.44; reconstructed_corners in gradients.hpp). The functions below
// taking a CornerState use these values wherever the first-order scheme has
// P_c and V_c; their overloads without one are first order.
struct CornerState {
  std::vector<double> pressure;
  CornerVectors velocity;
};

// P_c and V_c at every corner of cell c.
CornerState first_order_corners(const HydroState& s, const CellThermo& thermo);

// Impedance of Eq. 3 per cell, face and node, in its two-shock (Dukowicz)
// form rather than the paper's acoustic Z_c = rho_c a_c (see decisions.md):
// Z_cfp = rho_c (a_c + Gamma_c |(V_p - V_c) . n_pf|). It stays positive in a
// cold gas wherever the velocity jumps.
FaceCornerValues corner_impedances(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const std::vector<Vec3>& node_velocity);
// Second order: the jump is s_cfp = (V_p - V~_c(x_p)) . n_pf (our choice, see
// decisions.md).
FaceCornerValues corner_impedances(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const std::vector<Vec3>& node_velocity);

// Eq. 4, per node: M_p = sum_c sum_f S_pf Z_cfp (n_pf x n_pf) and
// B_p = sum_c sum_f S_pf [P_c n_pf + Z_cfp (n_pf x n_pf) V_c], over every face
// of every cell at p, boundary faces included (boundary conditions not yet
// applied).
struct NodalSystem {
  std::vector<Mat3> M;
  std::vector<Vec3> B;
};
NodalSystem assemble_nodal_system(const HydroState& s,
                                  const FaceVectors& faces,
                                  const CellThermo& thermo,
                                  const FaceCornerValues& impedance);
// Second order (thesis Eq. 2.43): P~_c(x_p) and V~_c(x_p) in B_p.
NodalSystem assemble_nodal_system(const HydroState& s,
                                  const FaceVectors& faces,
                                  const CornerState& corners,
                                  const FaceCornerValues& impedance);

// Nodal velocities V_p solving Eq. 4 with the two-shock Z_cfp, subject to the
// boundary conditions (outflow and prescribed pressures in B, symmetry and piston walls on
// V_p). Z_cfp depends on V_p, so each node's system is nonlinear; it is the
// gradient of a convex function of V_p, solved by Newton's method from the
// mean of the surrounding cell velocities (moved onto the walls). Where M_p is
// singular (cold cells all moving alike) the forces do not depend on V_p and
// it keeps that initial value. Throws
// NumericalFailure if Newton does not converge. The sums per node run over
// topology->corners (mesh::node_corners(s.mesh), built here if topology is
// null). On several ranks (mesh::Partition) the internal nodes are solved,
// iterating until the tests hold over all ranks, and the external nodes
// take their owners' V_p: collective.
std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const bc::BoundarySet& bcs,
                                   const StepTopology* topology = nullptr);
// Second order: the same solve with the corner values in B_p and in the
// two-shock jump, from the mean of the corner velocities V~_c(x_p) at each
// node. Outflow boundaries keep the owner cell's P_c as their prescribed
// pressure (and pressure boundaries their P*).
std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const bc::BoundarySet& bcs,
                                   const StepTopology* topology = nullptr);

// The boundary conditions of the nodal solve for one geometry, boundary set
// and set of cell pressures (one step stage): each node's prescribed wall
// velocity and wall basis (bc::wall_constraints, bc::wall_basis), and the
// prescribed-pressure forces (bc::pressure_bc_forces, with thermo.pressure
// for outflow). The two solves of a second-order stage share them.
struct NodalBoundary {
  std::vector<Vec3> wall_velocity;
  std::vector<bc::WallBasis> wall_bases;
  std::vector<bc::PressureForce> pressure_forces;
};
NodalBoundary nodal_boundary(const mesh::Mesh& m, const bc::BoundarySet& bcs,
                             const CellThermo& thermo);
// nodal_velocities with the boundary prepared by nodal_boundary, from the
// same mesh and thermo; the overloads above prepare their own.
std::vector<Vec3> nodal_velocities(const HydroState& s,
                                   const FaceVectors& faces,
                                   const CellThermo& thermo,
                                   const CornerState& corners,
                                   const NodalBoundary& boundary,
                                   const StepTopology* topology = nullptr);

// Nodal pressures of Eq. 3, P_cfp = P_c + Z_cfp (V_c - V_p) . n_pf, per cell,
// face and node (P_c on a degenerate face, S_pf = 0). At the V_p of a
// first-order solve these are the pressures the second-order gradients are
// built from (thesis Eq. 2.14).
FaceCornerValues nodal_pressures(const HydroState& s,
                                 const FaceVectors& faces,
                                 const CellThermo& thermo,
                                 const FaceCornerValues& impedance,
                                 const std::vector<Vec3>& node_velocity);
// Second order (thesis Eq. 2.44):
// P_cfp = P~_c(x_p) + Z_cfp (V~_c(x_p) - V_p) . n_pf.
FaceCornerValues nodal_pressures(const HydroState& s,
                                 const FaceVectors& faces,
                                 const CornerState& corners,
                                 const FaceCornerValues& impedance,
                                 const std::vector<Vec3>& node_velocity);

// Corner forces F_cp = sum_{f in F(c,p)} S_pf P_cfp n_pf, per corner g, with
// the nodal pressures of Eq. 3 (nodal_pressures).
CornerVectors corner_forces(const HydroState& s, const FaceVectors& faces,
                            const CellThermo& thermo, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity);
// Second order: with the P_cfp of thesis Eq. 2.44. At the V_p of the
// second-order nodal_velocities and Z at that V_p, the forces still balance
// at every node, so momentum and energy stay conserved.
CornerVectors corner_forces(const HydroState& s, const FaceVectors& faces,
                            const CornerState& corners, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity);

// The two parts of cell c's internal-energy rate under the corner forces of
// these corner values, impedances and nodal velocities (corner_forces):
// m_c d(eps_c)/dt = -sum_p F_cp . (V_p - V_c) = W_c + D_c, summed over the
// cell's face corners e (corner g, node p), with
//   W_c = -sum_e P~_g (V_p - V_c) . S_e n_e, the pdV power, and
//   D_c = -sum_e Z_e ((V~_g - V_p) . n_e) ((V_p - V_c) . S_e n_e),
// the entropy production (P~_g, V~_g the corner values). Where every corner
// velocity of c is V_c (first order, or chi_c(V) = 0), D_c = sum_e Z_e S_e
// ((V_p - V_c) . n_e)^2 >= 0, also in floating point.
struct EnergyRate {
  double work = 0.0;
  double production = 0.0;
};
EnergyRate cell_energy_rate(const HydroState& s, mesh::Index c, const FaceVectors& faces,
                            const CornerState& corners, const FaceCornerValues& impedance,
                            const std::vector<Vec3>& node_velocity);

// Eq. 1, forward Euler: m_c dV_c = -dt sum_p F_cp and
// m_c dE_c = -dt sum_p F_cp . V_p.
void update_cells(HydroState& s,
                  const CornerVectors& forces,
                  const std::vector<Vec3>& node_velocity, double dt);

// Eq. 2, forward Euler: x_p += dt V_p.
void move_nodes(mesh::Mesh& m, const std::vector<Vec3>& node_velocity, double dt);

// One first-order Lagrangian step of size dt: geometry, thermodynamics and
// nodal solve at t^n, then Eq. 1 and Eq. 2. bcs are the boundaries at t^n
// (bc::at_time; scheme_step does this). Returns the nodal velocities V_p
// used (for the timestep controller's volume criterion). topology as in
// nodal_velocities.
std::vector<Vec3> lagrangian_step(HydroState& s, const bc::BoundarySet& bcs,
                     const eos::EOS& eos, double dt,
                     const StepTopology* topology = nullptr);

}  // namespace hydro::lagrangian
