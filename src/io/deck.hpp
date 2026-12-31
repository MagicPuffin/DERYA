#pragma once

#include <array>
#include <iosfwd>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "bc.hpp"
#include "mesh.hpp"
#include "scheme.hpp"
#include "timestep.hpp"

namespace hydro::io {

using mesh::Vec3;

// Uniform initial state of a region: density, velocity and pressure (the
// specific internal energy follows from the EOS).
struct RegionState {
  double density = 0.0;
  Vec3 velocity = {0.0, 0.0, 0.0};
  double pressure = 0.0;
};

// Axis-aligned box [min, max) of the initial (perturbed) mesh. A cell belongs
// to the box when its centroid (mean of its nodes) is inside.
struct Region {
  Vec3 min = {0.0, 0.0, 0.0};
  Vec3 max = {0.0, 0.0, 0.0};
  RegionState state;
};

// Taylor-Green vortex (Georges' thesis Eqs. 3.4-3.5), an initial profile in
// place of the background and regions, sampled at each cell's centroid:
//   V = c1 (sin(pi x) cos(pi y), -cos(pi x) sin(pi y), 0),
//   P = density c1^2 / 4 (cos(2 pi x) + cos(2 pi y)) + c2, rho = density.
// c2 > density c1^2 / 2 keeps P positive (decisions.md).
struct TaylorGreen {
  double density = 1.0;
  double c1 = 1.0;
  double c2 = 1.0;
};

// Kidder's isentropic shell (Georges' thesis Eq. 3.10), an initial profile
// in place of the background and regions, sampled at each cell's centroid
// radius r: rho^(gamma-1) linear in r^2 from rho_inner at r_inner to
// rho_outer at r_outer, P = rho^gamma, at rest. The deck gives only the
// densities; the shell is the mesh's: cylindrical (dim 2, r = |(x, y)|) on a
// polar mesh, its r range (r_inner = mesh.x_min > 0, r_outer = mesh.x_max),
// or spherical (dim 3, r = |x|) on the eighth shell, between its spheres.
struct Kidder {
  double rho_inner = 1.0;
  double rho_outer = 2.0;
  double r_inner = 0.0;
  double r_outer = 0.0;
  int dim = 2;
};

// A radial profile from a table (Guderley), an initial state in place of
// the background and regions, sampled at each cell's centroid radius r in
// x-y: rho(r), the radial velocity u(r) (V = u (x, y, 0) / r, zero on the
// axis) and P(r). The table is the profile at t = 0 of a profile file (the
// format of tests/oracle_data/guderley.json: "profiles", each with "t" and
// the samples "x" (r, increasing), "density", "velocity", "pressure", and
// optionally "jumps"). Linear between samples, except that a point between
// two samples with a jump between them takes the sample on its own side (a
// point at the jump, the outer one), as the oracle comparisons do.
struct RadialProfile {
  std::string path;  // as resolved, for messages
  std::vector<double> r, density, velocity, pressure, jumps;
};

// The profile's (rho, u, P) at radius r. Throws std::runtime_error if r is
// outside the table's [r.front(), r.back()].
std::array<double, 3> radial_profile_at(const RadialProfile& profile, double r);

// Point blast (Sedov), one of two forms. With energy_per_length > 0, a point
// in x-y, a line source along z: energy_per_length times the slab's z
// thickness (mesh.max[2] - mesh.min[2]) goes, as internal energy, into the
// cells with a node on the line through `at` parallel to z (in x-y to 1e-12
// of the box size; at[2] is not used). On a slab one cell thick these are the
// cells with a node at `at`; on a forest refined in z, every layer's. With
// energy > 0 (energy_per_length 0), a point in 3D: energy goes into the
// cells with a node at `at` (to 1e-12 of the box size). Either way it is
// split by mass (so they share one eps), replacing their background internal
// energy. The rest of the state is the background's and the regions'.
struct EnergySpike {
  Vec3 at = {0.0, 0.0, 0.0};
  double energy_per_length = 0.0;
  double energy = 0.0;
};

// Prescribed energy source. TaylorGreen: thesis Eq. 3.6, with the constants
// of the deck's Taylor-Green profile, which keeps that profile stationary.
enum class EnergySourceType { None, TaylorGreen };

// Node perturbation applied to the structured mesh.
enum class MeshPerturbation { None, Saltzman };

// What builds the mesh from the deck's box: the structured generator
// (mesh::generate_structured_mesh), or a p4est brick forest of one tree per
// cell (forest::Forest::mesh), the same nodes numbered in another order. Not
// the forest on a polar axis.
enum class MeshProducer { Structured, Forest };

// A mesh of a forest's blocks in place of the box (forest/layouts.hpp, the
// v0.5 meshes): the paper's eighth sphere r <= radius (Sec. 6.4, Fig. 3),
// cells = 20 2^k along a radius; or Georges' eighth shell r_inner <= r <=
// radius (thesis Sec. 3.6), cells >= 1 along a radius. Its sides are the
// planes x, y, z = 0 and the spheres, in the boundary set's slots below.
enum class LayoutType { EighthSphere, EighthShell };
struct Layout {
  LayoutType type = LayoutType::EighthSphere;
  double radius = 0.0;   // the outer sphere's
  double r_inner = 0.0;  // the shell's inner sphere's; 0 for the eighth sphere
  int cells = 0;         // along a radius
};
// A layout's sides in bc::BoundarySet (forest::kPlaneX, ... agree): each
// plane in its axis's minimum side's slot, the outer sphere in x_max's, the
// shell's inner sphere in y_max's; z_max's is unused.
inline constexpr int kLayoutPlaneX = 0;
inline constexpr int kLayoutOuter = 1;
inline constexpr int kLayoutPlaneY = 2;
inline constexpr int kLayoutInner = 3;
inline constexpr int kLayoutPlaneZ = 4;

// Initial refinement of a forest mesh: every leaf whose center (the mapped
// center of its octant) lies in the box [min, max) is refined, recursively,
// until it reaches level, or the highest level of the boxes that contain
// it; then 2:1 balance refines around them (forest::Forest::refine).
struct RefineRegion {
  Vec3 min = {0.0, 0.0, 0.0};
  Vec3 max = {0.0, 0.0, 0.0};
  int level = 1;
};

// The deepest level a deck may ask for: 18, p4est's deepest octant level
// before mid-2020 (P8EST_OLD_QMAXLEVEL); this p4est's is 29
// (forest::kMaxLevel), far beyond any mesh this machine holds.
inline constexpr int kMaxRefineLevel = 18;

// How the mesh moves (paper Sec. 6.2): Lagrange, with the flow; or indirect
// Euler, a Lagrangian step of the deck's scheme and then the swept-face remap
// (remap::remap, at remap_order) back to the initial mesh, every step. Euler
// takes no piston (its boundary would leave the initial mesh's).
enum class AleMode { Lagrange, Euler };
struct Ale {
  AleMode mode = AleMode::Lagrange;
  int remap_order = 2;
};

// Regridding of a forest mesh (amr::regrid, paper Sec. 5): every `stride`
// steps, after the step (in Euler mode, after its remap), each cell is
// flagged by one of:
//   - static regions (Task 37): towards its target level, one level per
//     regrid (refined below it, coarsened above it when its whole family
//     is). A cell's target is the highest level of the regions active at
//     the step's end time t (from <= t < until) whose box [min, max)
//     contains its centroid (the mean of its nodes), else 0;
//   - a criterion (paper Sec. 5.3, amr::indicator and amr::flags): Adiff or
//     Ao2 at threshold T, coarsening below coarsen_ratio T, refinement up to
//     max_level, a buffer of `buffer` cells around the cells asking for it.
// The preprocessing and AMR remaps are of remap_order.
enum class AmrCriterionType { Adiff, Ao2 };
struct AmrCriterion {
  AmrCriterionType type = AmrCriterionType::Ao2;
  double threshold = 0.0;
  double coarsen_ratio = 0.2;
  int max_level = 0;
  int buffer = 1;
};
struct AmrRegion {
  Vec3 min = {0.0, 0.0, 0.0};
  Vec3 max = {0.0, 0.0, 0.0};
  int level = 0;
  double from = 0.0;
  double until = std::numeric_limits<double>::infinity();
};
struct Amr {
  long stride = 10;
  int remap_order = 2;
  // Exactly one of the two is given.
  std::vector<AmrRegion> regions;
  std::optional<AmrCriterion> criterion;
};

// A dump at time t, written to path (relative to the current directory).
struct DumpRequest {
  double t = 0.0;
  std::string path;
};

// Input deck of hydro_run (JSON; schema in docs/deck_format.md). Only what
// Sod, Noh and Saltzman-type setups need: one structured mesh (optionally
// perturbed) or a layout of forest blocks, an ideal gas, one boundary per
// side, a background state overridden by boxes in order (the last box
// containing a cell wins), and time control, and the scheme (first order
// unless the deck asks for more); or, instead of the background and boxes,
// the Taylor-Green profile, with its energy source, Kidder's shell, or a
// radial profile from a table.
struct Deck {
  // The box; unused (its defaults) when the deck gives a layout.
  mesh::StructuredMeshSpec mesh;
  // Set: the mesh is this forest of blocks (producer Forest), not the box's.
  std::optional<Layout> layout;
  MeshPerturbation perturbation = MeshPerturbation::None;
  MeshProducer producer = MeshProducer::Structured;
  // The forest's refinement at t = 0, empty for none.
  std::vector<RefineRegion> refine;
  double gamma = 0.0;
  bc::BoundarySet boundaries;
  RegionState background;
  std::vector<Region> regions;
  // Set: the initial state is this profile (no background, no regions).
  std::optional<TaylorGreen> taylor_green;
  // Set: the initial state is Kidder's shell (no background, no regions).
  std::optional<Kidder> kidder;
  // Set: the initial state is this radial profile (no background, no regions).
  std::optional<RadialProfile> radial_profile;
  // Set: a point blast on top of the background and regions.
  std::optional<EnergySpike> energy_spike;
  EnergySourceType source = EnergySourceType::None;
  double t_end = 0.0;
  // dt^0 = min(dt_initial, CFL); infinity means CFL alone.
  double dt_initial = std::numeric_limits<double>::infinity();
  timestep::TimestepParams timestep;
  lagrangian::Scheme scheme;
  Ale ale;
  // Set: the forest is regridded during the run.
  std::optional<Amr> amr;
  long max_steps = std::numeric_limits<long>::max();
  // Steps between progress lines in the log; 0 for none.
  long log_every = 100;
  // Final-state dump; empty when the deck names none.
  std::string output;
  // Intermediate dumps, in increasing time, each strictly inside (0, t_end):
  // the run lands a step on each time and writes the state there.
  std::vector<DumpRequest> dumps;
  // Non-fatal problems found while reading (e.g. the thin-slab guard).
  std::vector<std::string> warnings;
};

// Parses a deck. Throws std::runtime_error naming the offending key on a
// missing required key, an unknown key (to catch typos), a value of the
// wrong type, or an out-of-range value. Files the deck reads (the radial
// profile) are relative to base_dir, the deck's directory in read_deck (the
// current directory when empty), and read here: a missing or malformed one
// is a deck error too.
Deck parse_deck(const std::string& json_text, const std::string& base_dir = "");
Deck read_deck(const std::string& path);

// Thin-slab guard (decisions.md, "Lagrangian timestep"): one warning per
// single-cell direction that is thinner than the smallest cell size of the
// multi-cell directions, since lambda_c would then limit dt for no physical
// reason. Empty when every direction has several cells, or none has. On a
// polar mesh the y cells are arcs, measured at the middle of the innermost
// ring.
std::vector<std::string> thin_slab_warnings(const mesh::StructuredMeshSpec& spec);

}  // namespace hydro::io
