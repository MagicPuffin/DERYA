#include "criteria.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "gradients.hpp"
#include "remap.hpp"

namespace hydro::amr {

namespace {

using lagrangian::Mat3;
using lagrangian::Vec3;
using mesh::Index;

// Eq. 27's motion threshold on |V| / a.
constexpr double kMoving = 1e-6;
// |V_c| at or below this fraction of the largest |V_c'| over C(P(c)) counts
// as rest: the residuals' norm replaces their projection on V_c's direction
// (the SP-V limiter's rule, decisions.md, "Limiter: SP-V").
constexpr double kNegligibleSpeed = 1e-2;

double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec3 times(const Mat3& g, const Vec3& d) { return {dot(g[0], d), dot(g[1], d), dot(g[2], d)}; }

// sqrt(sum / count) / scale: 0 for a zero sum, infinity over a zero scale.
double normalized_rms(double sum, std::size_t count, double scale) {
  if (sum == 0.0) return 0.0;
  if (!(scale > 0.0)) return std::numeric_limits<double>::infinity();
  return std::sqrt(sum / static_cast<double>(count)) / scale;
}

// The cell values the criteria read.
struct Fields {
  std::vector<double> density, pressure, sound_speed;
  std::vector<Vec3> velocity;
};

// A gradient set of Eq. 31 and the points it extrapolates from; a null
// density gradient leaves the density out (the hydro's has none).
struct Reconstruction {
  const std::vector<Vec3>* centers;
  const std::vector<Vec3>* density;
  const std::vector<Vec3>* pressure;
  const std::vector<Mat3>* velocity;
};

// A_rho, A_P and A_V of cell c (Eqs. 29 and 31): with r null, Adiff's
// differences; otherwise Ao2's residuals of r's reconstruction.
struct Terms {
  double density = 0.0, pressure = 0.0, velocity = 0.0;
};
Terms terms(const Fields& f, const lagrangian::NodeNeighborhoods& nbr, const Reconstruction* r,
            Index c) {
  const Vec3& vc = f.velocity[c];
  const double speed = std::sqrt(dot(vc, vc));
  double fastest = 0.0;
  for (const Index n : nbr[c]) fastest = std::max(fastest, std::sqrt(dot(f.velocity[n], f.velocity[n])));
  const bool rest = speed <= kNegligibleSpeed * fastest;
  const Vec3 u = rest ? Vec3{} : Vec3{vc[0] / speed, vc[1] / speed, vc[2] / speed};
  double sum_rho = 0.0, sum_p = 0.0, sum_v = 0.0;
  for (const Index n : nbr[c]) {
    double d_rho = f.density[n] - f.density[c];
    double d_p = f.pressure[n] - f.pressure[c];
    Vec3 d_v = sub(f.velocity[n], vc);
    if (r) {
      // phi_c' minus c's reconstruction at c' (Eq. 31's residual, its sign
      // read so that a linear field gives zero; criteria.hpp).
      const Vec3 dx = sub((*r->centers)[n], (*r->centers)[c]);
      if (r->density) d_rho -= dot(dx, (*r->density)[c]);
      d_p -= dot(dx, (*r->pressure)[c]);
      const Vec3 dv = times((*r->velocity)[c], dx);
      for (int d = 0; d < 3; ++d) d_v[d] -= dv[d];
    }
    sum_rho += d_rho * d_rho;
    sum_p += d_p * d_p;
    const double along = dot(d_v, u);
    sum_v += rest ? dot(d_v, d_v) : along * along;
  }
  const std::size_t card = nbr[c].size();
  Terms t;
  t.density = normalized_rms(sum_rho, card, f.density[c]);
  t.pressure = normalized_rms(sum_p, card, f.pressure[c]);
  t.velocity = normalized_rms(sum_v, card, std::max(f.sound_speed[c], speed));
  return t;
}

}  // namespace

Indicator indicator(const lagrangian::HydroState& s, const bc::BoundarySet& bcs,
                    const eos::EOS& eos, Criterion criterion,
                    const lagrangian::NodeNeighborhoods& neighborhoods,
                    const lagrangian::StepTopology* topology) {
  const mesh::Mesh& m = s.mesh;
  const Index cells = m.num_cells();
  if (neighborhoods.size() != static_cast<std::size_t>(cells)) {
    throw std::invalid_argument("indicator: neighborhoods are not the mesh's");
  }
  const auto faces = lagrangian::cell_face_vectors(m);
  const lagrangian::CellThermo thermo = lagrangian::cell_thermo(s, faces, eos);
  Fields f{thermo.density, thermo.pressure, thermo.sound_speed, std::vector<Vec3>(cells)};
  for (Index c = 0; c < cells; ++c) f.velocity[c] = {s.vel_x[c], s.vel_y[c], s.vel_z[c]};

  Indicator result;
  result.metric.assign(cells, 0.0);
  result.moving.assign(cells, false);
  for (Index c = 0; c < cells; ++c) {
    for (const Index n : neighborhoods[c]) {
      const double speed = std::sqrt(dot(f.velocity[n], f.velocity[n]));
      // speed / a > kMoving, a = 0 included.
      if (speed > kMoving * f.sound_speed[n]) result.moving[c] = true;
    }
  }

  if (criterion == Criterion::Adiff) {
    for (Index c = 0; c < cells; ++c) {
      const Terms t = terms(f, neighborhoods, nullptr, c);
      result.metric[c] = std::sqrt(t.pressure * t.pressure + t.density * t.density +
                                   t.velocity * t.velocity);
    }
    return result;
  }

  // Ao2: the remap's least-squares gradients about the volume centroids...
  const std::vector<Vec3> centroids = remap::cell_geometry(m).centroid;
  const auto g_rho = remap::least_squares_gradients(m, bcs, f.density, neighborhoods);
  const auto g_p = remap::least_squares_gradients(m, bcs, f.pressure, neighborhoods);
  const auto g_v = remap::least_squares_gradients(m, bcs, f.velocity, neighborhoods);
  const Reconstruction amr{&centroids, &g_rho, &g_p, &g_v};
  // ... and the hydro's Green gradients about the node averages, from a
  // first-order nodal solve (lagrangian::second_order_fluxes' first part).
  const std::vector<Vec3> centers = lagrangian::cell_centers(m);
  const auto V1 = lagrangian::nodal_velocities(s, faces, thermo, bcs, topology);
  const auto P1 = lagrangian::nodal_pressures(
      s, faces, thermo, lagrangian::corner_impedances(s, faces, thermo, V1), V1);
  const lagrangian::CellGradients green = lagrangian::cell_gradients(m, faces, P1, V1);
  const Reconstruction hyd{&centers, nullptr, &green.pressure, &green.velocity};
  for (Index c = 0; c < cells; ++c) {
    const Terms a = terms(f, neighborhoods, &amr, c);
    const Terms h = terms(f, neighborhoods, &hyd, c);
    result.metric[c] = std::sqrt(
        a.density * a.density + std::max(a.pressure * a.pressure + a.velocity * a.velocity,
                                         h.pressure * h.pressure + h.velocity * h.velocity));
  }
  return result;
}

std::vector<int> flags(const Indicator& indicator, const std::vector<int>& level,
                       const lagrangian::NodeNeighborhoods& neighborhoods,
                       const FlagParams& params, const mesh::Mesh* mesh) {
  const std::size_t cells = level.size();
  if (indicator.metric.size() != cells || indicator.moving.size() != cells ||
      neighborhoods.size() != cells) {
    throw std::invalid_argument("flags: sizes differ");
  }
  if (params.buffer < 0 || params.max_level < 0 || !(params.threshold > 0.0) ||
      !(params.coarsen_ratio >= 0.0 && params.coarsen_ratio < 1.0)) {
    throw std::invalid_argument("flags: bad parameters");
  }
  // The cells asking for refinement, then the buffer around them.
  std::vector<char> refine(cells, 0);
  for (std::size_t c = 0; c < cells; ++c) {
    refine[c] = indicator.metric[c] > params.threshold && indicator.moving[c];
  }
  if (mesh) mesh::sync_ghost_cells(*mesh, refine);
  for (int layer = 0; layer < params.buffer; ++layer) {
    std::vector<char> grown = refine;
    for (std::size_t c = 0; c < cells; ++c) {
      if (!refine[c]) continue;
      for (const Index n : neighborhoods[static_cast<Index>(c)]) grown[n] = 1;
    }
    refine = std::move(grown);
    if (mesh) mesh::sync_ghost_cells(*mesh, refine);
  }
  const double coarsen_below = params.coarsen_ratio * params.threshold;
  std::vector<int> flag(cells, 0);
  for (std::size_t c = 0; c < cells; ++c) {
    if (refine[c]) {
      if (level[c] < params.max_level) flag[c] = 1;
    } else if (indicator.metric[c] < coarsen_below && level[c] > 0) {
      flag[c] = -1;
    }
  }
  return flag;
}

}  // namespace hydro::amr
