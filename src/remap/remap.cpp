#include "remap.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>

#include "sync.hpp"

namespace hydro::remap {

namespace {

// Eigenvalues below this fraction of the largest are dropped from the
// least-squares normal matrix (directions the stencil does not span).
constexpr double kRankTolerance = 1e-12;
// A move is halved at most this many times before the remap gives up.
constexpr int kMaxHalvings = 10;
// Round-off by which the FCR widens each bound, relative to the bound
// times the volume (see remap_once).
constexpr double kBoundRoundoff = 1e-12;

double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Vec3 node(const mesh::Mesh& m, Index p) { return {m.node_x[p], m.node_y[p], m.node_z[p]}; }
Vec3 node(const Positions& x, Index p) { return {x.x[p], x.y[p], x.z[p]}; }

// Six times the signed volume of the tetrahedron (o, a, b, c), positive when
// (a, b, c) turns counter-clockwise seen from o's far side.
double volume6(const Vec3& o, const Vec3& a, const Vec3& b, const Vec3& c) {
  return dot(sub(a, o), cross(sub(b, o), sub(c, o)));
}

// The center p*_f of face f: the mean of its nodes, summed as
// mesh::face_area_vectors does.
template <class Points>
Vec3 face_center(const mesh::Mesh& m, const Points& x, Index f) {
  const mesh::IndexRange fn = m.face_nodes_of(f);
  const double count = fn.size();
  Vec3 center = {0.0, 0.0, 0.0};
  for (const Index p : fn) {
    const Vec3 xp = node(x, p);
    for (int d = 0; d < 3; ++d) center[d] += xp[d] / count;
  }
  return center;
}

std::vector<Vec3> face_centers(const mesh::Mesh& m) {
  std::vector<Vec3> centers(m.num_faces());
#pragma omp parallel for schedule(static)
  for (Index f = 0; f < m.num_faces(); ++f) centers[f] = face_center(m, m, f);
  return centers;
}

// Volume swept by triangle (a, b, c) moving to (a2, b2, c2): the closed
// surface of the new triangle, the old one reversed and the three sides
// (u, v, v2, u2), each side the mean of its two triangulations, by the
// divergence theorem about a (so the old triangle adds nothing).
double swept_triangle(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& a2,
                      const Vec3& b2, const Vec3& c2) {
  const Vec3& o = a;
  const auto side = [&](const Vec3& u, const Vec3& v, const Vec3& u2, const Vec3& v2) {
    return 0.5 * (volume6(o, u, v, v2) + volume6(o, u, v2, u2) + volume6(o, u, v, u2) +
                  volume6(o, v, v2, u2));
  };
  const double v6 =
      volume6(o, a2, b2, c2) + side(a, b, a2, b2) + side(b, c, b2, c2) + side(c, a, c2, a2);
  return v6 / 6.0;
}

// Wall faces (symmetry, piston) sweep nothing into the domain.
bool is_wall(const mesh::Mesh& m, const bc::BoundarySet& bcs, Index f) {
  const int side = m.face_boundary[f];
  if (side == mesh::kInteriorFace) return false;
  const bc::BoundaryType t = bcs[side].type;
  return t == bc::BoundaryType::Symmetry || t == bc::BoundaryType::Piston;
}

// Eigen-decomposition of a symmetric 3x3 matrix a by cyclic Jacobi
// rotations (Numerical Recipes, Sec. 11.1): a becomes diagonal (the
// eigenvalues), v's columns the eigenvectors.
void symmetric_eigen(double a[3][3], double v[3][3]) {
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) v[i][j] = i == j ? 1.0 : 0.0;
  }
  for (int sweep = 0; sweep < 50; ++sweep) {
    const double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
    const double diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
    if (off <= 1e-36 * diag || off == 0.0) return;
    for (int p = 0; p < 2; ++p) {
      for (int q = p + 1; q < 3; ++q) {
        if (a[p][q] == 0.0) continue;
        const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0);
        const double s = t * c;
        // a = J^T a J and v = v J, J the rotation in the (p, q) plane.
        double j[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        j[p][p] = c;
        j[q][q] = c;
        j[p][q] = s;
        j[q][p] = -s;
        double aj[3][3], va[3][3];
        for (int r = 0; r < 3; ++r) {
          for (int k = 0; k < 3; ++k) {
            aj[r][k] = a[r][0] * j[0][k] + a[r][1] * j[1][k] + a[r][2] * j[2][k];
            va[r][k] = v[r][0] * j[0][k] + v[r][1] * j[1][k] + v[r][2] * j[2][k];
          }
        }
        for (int r = 0; r < 3; ++r) {
          for (int k = 0; k < 3; ++k) {
            a[r][k] = j[0][r] * aj[0][k] + j[1][r] * aj[1][k] + j[2][r] * aj[2][k];
            v[r][k] = va[r][k];
          }
        }
        a[p][q] = a[q][p] = 0.0;
      }
    }
  }
}

// The symmetry walls the stencils are mirrored across: per node, a bit per
// wall side it lies on; per wall side, its plane (unit normal, a point).
struct Walls {
  std::vector<unsigned> node_mask;
  std::array<Vec3, mesh::kNumSides> normal{};
  std::array<Vec3, mesh::kNumSides> point{};
};

Walls find_walls(const mesh::Mesh& m, const bc::BoundarySet& bcs) {
  Walls w;
  w.node_mask.assign(m.num_nodes(), 0u);
  // Each side's plane is summed over every wall face of the mesh, in face
  // order: the steps (a point, or an area term) of this rank's faces (those
  // of its cells, in local order), then every rank's in rank order, which is
  // the global face order, replayed alike on every rank.
  struct Step {
    int side;
    int point;  // 1: w.point[side] = x; 0: area[side] += x
    Vec3 x;
  };
  std::vector<Step> steps;
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (!is_wall(m, bcs, f)) continue;
    const int side = m.face_boundary[f];
    const mesh::IndexRange fn = m.face_nodes_of(f);
    for (const Index p : fn) w.node_mask[p] |= 1u << side;
    if (!m.owns_cell(m.face_owner[f])) continue;
    steps.push_back({side, 1, node(m, fn[0])});
    // The face's area vector, as twice the sum over its fan from node 0.
    for (Index k = 1; k + 1 < fn.size(); ++k) {
      steps.push_back({side, 0, cross(sub(node(m, fn[k]), node(m, fn[0])),
                                      sub(node(m, fn[k + 1]), node(m, fn[0])))});
    }
  }
  std::array<Vec3, mesh::kNumSides> area{};
  for (const Step& step : mesh::all_gather(m, steps)) {
    if (step.point) {
      w.point[step.side] = step.x;
    } else {
      for (int d = 0; d < 3; ++d) area[step.side][d] += step.x[d];
    }
  }
  for (int side = 0; side < mesh::kNumSides; ++side) {
    const double norm = std::sqrt(dot(area[side], area[side]));
    if (norm > 0.0) {
      for (int d = 0; d < 3; ++d) w.normal[side][d] = area[side][d] / norm;
    }
  }
  return w;
}

// The mirror image of a point and of a vector across the walls in mask.
Vec3 reflect_point(Vec3 x, unsigned mask, const Walls& w) {
  for (int side = 0; side < mesh::kNumSides; ++side) {
    if (!(mask & (1u << side))) continue;
    const double h = 2.0 * dot(sub(x, w.point[side]), w.normal[side]);
    for (int d = 0; d < 3; ++d) x[d] -= h * w.normal[side][d];
  }
  return x;
}
Vec3 reflect_vector(Vec3 v, unsigned mask, const Walls& w) {
  for (int side = 0; side < mesh::kNumSides; ++side) {
    if (!(mask & (1u << side))) continue;
    const double h = 2.0 * dot(v, w.normal[side]);
    for (int d = 0; d < 3; ++d) v[d] -= h * w.normal[side][d];
  }
  return v;
}

// The stencil of cell c, ghost cells included: the cells of C(P(c)), and the
// mirror images of c' in C(P(c)) across each set S of walls such that c and
// c' share a node on every wall of S (the cells across the walls that would
// share a node with c). An image's scalars are c''s, its vector (the N
// values from vector_first on, if vector_first >= 0) reflected. Without
// `coarser`, the cells of a lower level than c (Mesh::cell_level) are left
// out, with their images. visit(x, values) is called for each member but c
// itself.
template <std::size_t N, class Visit>
void visit_stencil(const mesh::Mesh& m, const Walls* walls, const std::vector<Vec3>& centroid,
                   const std::vector<std::array<double, N>>& value, int vector_first,
                   const lagrangian::NodeNeighborhoods& neighborhoods, bool coarser, Index c,
                   Visit&& visit) {
  const mesh::IndexRange nodes = m.cell_nodes_of(c);
  unsigned cell_mask = 0;
  if (walls) {
    for (const Index p : nodes) cell_mask |= walls->node_mask[p];
  }
  const bool levels = !coarser && !m.cell_level.empty();
  for (const Index n : neighborhoods[c]) {
    if (levels && m.cell_level[n] < m.cell_level[c]) continue;
    if (n != c) visit(centroid[n], value[n]);
    if (!cell_mask) continue;
    // The wall sets S (as bits of a 64-bit set over the 6-bit masks) on
    // which c and n share a node.
    std::uint64_t sets = 0;
    const mesh::IndexRange other = m.cell_nodes_of(n);
    for (const Index p : nodes) {
      const unsigned mp = walls->node_mask[p];
      if (!mp || std::find(other.begin(), other.end(), p) == other.end()) continue;
      for (unsigned S = mp; S; S = (S - 1) & mp) sets |= std::uint64_t{1} << S;
    }
    for (unsigned S = 1; S < 64; ++S) {
      if (!(sets & (std::uint64_t{1} << S))) continue;
      std::array<double, N> v = value[n];
      if (vector_first >= 0) {
        const auto k = static_cast<std::size_t>(vector_first);
        const Vec3 r = reflect_vector({v[k], v[k + 1], v[k + 2]}, S, *walls);
        for (int d = 0; d < 3; ++d) v[k + d] = r[d];
      }
      visit(reflect_point(centroid[n], S, *walls), v);
    }
  }
}

// Least-squares gradients of N cell fields at once (least_squares_gradients),
// over visit_stencil's members but the coarser cells: one normal matrix per
// cell, inverted on its range.
template <std::size_t N>
std::vector<std::array<Vec3, N>> lsq_gradients(
    const mesh::Mesh& m, const Walls* walls, const std::vector<Vec3>& centroid,
    const std::vector<std::array<double, N>>& value, int vector_first,
    const lagrangian::NodeNeighborhoods& neighborhoods) {
  const auto cells = static_cast<Index>(centroid.size());
  std::vector<std::array<Vec3, N>> grad(cells);
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < cells; ++c) {
    double a[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    std::array<Vec3, N> b{};
    visit_stencil(m, walls, centroid, value, vector_first, neighborhoods, false, c,
                  [&](const Vec3& x, const std::array<double, N>& v) {
                    const Vec3 d = sub(x, centroid[c]);
                    const double w = 1.0 / dot(d, d);
                    for (int i = 0; i < 3; ++i) {
                      for (int k = 0; k < 3; ++k) a[i][k] += w * d[i] * d[k];
                    }
                    for (std::size_t q = 0; q < N; ++q) {
                      const double dv = w * (v[q] - value[c][q]);
                      for (int i = 0; i < 3; ++i) b[q][i] += dv * d[i];
                    }
                  });
    double e[3][3];
    symmetric_eigen(a, e);
    const double largest = std::max({a[0][0], a[1][1], a[2][2]});
    std::array<Vec3, N>& g = grad[c];
    for (std::size_t q = 0; q < N; ++q) g[q] = {0.0, 0.0, 0.0};
    if (!(largest > 0.0)) continue;
    for (int k = 0; k < 3; ++k) {
      const double lambda = a[k][k];
      if (!(lambda > kRankTolerance * largest)) continue;
      const Vec3 u = {e[0][k], e[1][k], e[2][k]};
      for (std::size_t q = 0; q < N; ++q) {
        const double coef = dot(u, b[q]) / lambda;
        for (int i = 0; i < 3; ++i) g[q][i] += coef * u[i];
      }
    }
  }
  return grad;
}

// Geometry of a cell field's per-volume values: the cell's extensive
// quantities and their values per unit volume.
struct CellValues {
  std::vector<Values> total;      // m, m V, m eps, m |V|^2 / 2
  std::vector<Values> per_volume;  // total / V_c
};

CellValues cell_values(const lagrangian::HydroState& s, const std::vector<double>& volume) {
  const Index n = s.mesh.num_cells();
  CellValues v;
  v.total.resize(n);
  v.per_volume.resize(n);
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < n; ++c) {
    const double m = s.mass[c];
    const Vec3 u = {s.vel_x[c], s.vel_y[c], s.vel_z[c]};
    const double kinetic = 0.5 * dot(u, u);
    Values& t = v.total[c];
    t[kMass] = m;
    t[kMomentumX] = m * u[0];
    t[kMomentumY] = m * u[1];
    t[kMomentumZ] = m * u[2];
    t[kInternal] = m * (s.total_energy[c] - kinetic);
    t[kKinetic] = m * kinetic;
    for (int q = 0; q < kQuantities; ++q) v.per_volume[c][q] = t[q] / volume[c];
  }
  return v;
}

// Least-squares gradients of the per-volume values rho, times their
// Barth-Jespersen factors (Reconstruction).
std::vector<Gradients> limited_gradients(const mesh::Mesh& m, const bc::BoundarySet& bcs,
                                         const CellGeometry& geom, const std::vector<Values>& rho,
                                         const lagrangian::NodeNeighborhoods& nbr) {
  const Index cells = m.num_cells();
  const Walls walls = find_walls(m, bcs);
  std::vector<Gradients> grad = lsq_gradients(m, &walls, geom.centroid, rho, kMomentumX, nbr);
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < cells; ++c) {
    // Barth-Jespersen: controls over the whole stencil, ghosts included.
    Values lo = rho[c], hi = rho[c];
    visit_stencil(m, &walls, geom.centroid, rho, kMomentumX, nbr, true, c,
                  [&](const Vec3&, const Values& v) {
                    for (int q = 0; q < kQuantities; ++q) {
                      lo[q] = std::min(lo[q], v[q]);
                      hi[q] = std::max(hi[q], v[q]);
                    }
                  });
    Values chi;
    chi.fill(1.0);
    for (const Index p : m.cell_nodes_of(c)) {
      const Vec3 dx = sub(node(m, p), geom.centroid[c]);
      for (int q = 0; q < kQuantities; ++q) {
        const double jump = dot(grad[c][q], dx);
        double gamma = 1.0;
        if (jump > 0.0) gamma = std::min((hi[q] - rho[c][q]) / jump, 1.0);
        if (jump < 0.0) gamma = std::min((lo[q] - rho[c][q]) / jump, 1.0);
        chi[q] = std::min(chi[q], gamma);
      }
    }
    for (int q = 0; q < kQuantities; ++q) {
      for (int d = 0; d < 3; ++d) grad[c][q][d] *= chi[q];
    }
  }
  // A ghost's stencil reaches beyond this rank's cells: its owner's.
  mesh::sync_ghost_cells(m, grad);
  return grad;
}

// The tetrahedron (a, b, p*_f, x_d) of a face triangle and its donor d:
// its volume (positive when x_d lies on the donor's side of the triangle)
// and its centroid.
struct Tetrahedron {
  double volume;
  Vec3 centroid;
};
Tetrahedron donor_tetrahedron(const Vec3& a, const Vec3& b, const Vec3& center,
                              const Vec3& donor_centroid, bool donor_is_owner) {
  // (a, b, p*_f) is oriented out of the owner.
  const double v6 = volume6(donor_centroid, a, b, center);
  Tetrahedron t;
  t.volume = (donor_is_owner ? v6 : -v6) / 6.0;
  for (int d = 0; d < 3; ++d) t.centroid[d] = 0.25 * (a[d] + b[d] + center[d] + donor_centroid[d]);
  return t;
}

// Whether every triangle that sweeps a non-zero volume fits a surrogate
// prism in its donor's tetrahedron (|V| < its volume): the ALE CFL, over all
// ranks (an external face's donor may be on none of this rank's cells; its
// cells' owners judge it).
bool move_fits(const mesh::Mesh& m, const bc::BoundarySet& bcs, const std::vector<double>& swept,
               const std::vector<Vec3>& centers, const std::vector<Vec3>& centroid) {
  bool fits = true;
#pragma omp parallel for schedule(static) reduction(&& : fits)
  for (Index f = 0; f < m.num_faces(); ++f) {
    if (is_wall(m, bcs, f) || m.external_face(f)) continue;
    const mesh::IndexRange fn = m.face_nodes_of(f);
    const Index owner = m.face_owner[f], neighbor = m.face_neighbor[f];
    for (Index k = 0; k < fn.size(); ++k) {
      const double V = swept[m.face_node_offset[f] + k];
      if (V == 0.0) continue;
      const bool from_owner = V < 0.0 || neighbor == mesh::kNoCell;
      const Index donor = from_owner ? owner : neighbor;
      const Tetrahedron t = donor_tetrahedron(node(m, fn[k]), node(m, fn[(k + 1) % fn.size()]),
                                              centers[f], centroid[donor], from_owner);
      if (!(std::abs(V) < t.volume)) fits = false;
    }
  }
  return !mesh::global_any(m, !fits);
}

// d in [0, 1]: the largest d such that q(x) = a2 x^2 + a1 x + a0 >= 0 for
// every x in [0, d], given a0 >= 0 (the smallest root in [0, 1], or 1).
double first_crossing(double a2, double a1, double a0) {
  if (a0 == 0.0 && (a1 < 0.0 || (a1 == 0.0 && a2 < 0.0))) return 0.0;
  double best = 1.0;
  const auto consider = [&](double r) {
    if (r > 0.0 && r < best) best = r;
  };
  if (a2 == 0.0) {
    if (a1 < 0.0) consider(-a0 / a1);
  } else {
    const double disc = a1 * a1 - 4.0 * a2 * a0;
    if (disc >= 0.0) {
      const double root = std::sqrt(disc);
      const double h = -0.5 * (a1 + (a1 >= 0.0 ? root : -root));
      if (h != 0.0) {
        consider(h / a2);
        consider(a0 / h);
      }
    }
  }
  // A double root (q touching zero) counts as a crossing.
  return best;
}

// Per face: the volume its triangles sweep, and the low-order fluxes and
// second-order corrections of each quantity (owner's sign: + into the
// owner).
struct FaceFluxes {
  std::vector<double> volume;
  std::vector<Values> low;
  std::vector<Values> correction;
};

// One remap from s's positions to `to`, which fit (move_fits).
void remap_once(lagrangian::HydroState& s, const Positions& to, const bc::BoundarySet& bcs,
                int order, const lagrangian::NodeNeighborhoods& nbr,
                const std::vector<double>& swept, const std::vector<Vec3>& centers,
                const CellGeometry& geom, RemapStats& stats) {
  const mesh::Mesh& m = s.mesh;
  const Index cells = m.num_cells();
  const Index faces = m.num_faces();
  const CellValues values = cell_values(s, geom.volume);
  const std::vector<Values>& rho = values.per_volume;

  // Limited least-squares gradients (second order).
  std::vector<Gradients> grad;
  if (order == 2) grad = limited_gradients(m, bcs, geom, rho, nbr);

  // Face fluxes, triangle by triangle (Eqs. 10-12).
  FaceFluxes flux;
  flux.volume.assign(faces, 0.0);
  flux.low.assign(faces, Values{});
  flux.correction.assign(faces, Values{});
  // An external face's flux would only change a ghost, whose state comes
  // from its owner after the remap.
#pragma omp parallel for schedule(static)
  for (Index f = 0; f < faces; ++f) {
    if (is_wall(m, bcs, f) || m.external_face(f)) continue;
    const mesh::IndexRange fn = m.face_nodes_of(f);
    const Index owner = m.face_owner[f], neighbor = m.face_neighbor[f];
    for (Index k = 0; k < fn.size(); ++k) {
      const double V = swept[m.face_node_offset[f] + k];
      if (V == 0.0) continue;
      const bool from_owner = V < 0.0 || neighbor == mesh::kNoCell;
      const Index donor = from_owner ? owner : neighbor;
      flux.volume[f] += V;
      for (int q = 0; q < kQuantities; ++q) flux.low[f][q] += V * rho[donor][q];
      if (order != 2) continue;
      // The surrogate prism (Sec. 3.3): the tetrahedron T = (a, b, p*_f,
      // x_d) less its homothetic copy about x_d, of ratio s = (1 - r)^(1/3),
      // r = |V| / V_T. Its centroid is x_d + k (G_T - x_d), k = (1 - s^4) /
      // (1 - s^3), written without the cancellation as r -> 0 (where it
      // tends to the triangle's centroid).
      const Vec3& xd = geom.centroid[donor];
      const Tetrahedron t = donor_tetrahedron(node(m, fn[k]), node(m, fn[(k + 1) % fn.size()]),
                                              centers[f], xd, from_owner);
      const double ratio = std::cbrt(1.0 - std::abs(V) / t.volume);
      const double scale = (1.0 + ratio + ratio * ratio + ratio * ratio * ratio) /
                           (1.0 + ratio + ratio * ratio);
      Vec3 offset;  // C - x_d
      for (int d = 0; d < 3; ++d) offset[d] = scale * (t.centroid[d] - xd[d]);
      for (int q = 0; q < kQuantities; ++q) flux.correction[f][q] += V * dot(grad[donor][q], offset);
    }
  }

  // Low-order update, and the remapped volume V_c + sum of swept volumes.
  std::vector<Values> low(cells);
  std::vector<double> volume(cells);
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < cells; ++c) {
    low[c] = values.total[c];
    volume[c] = geom.volume[c];
    for (const Index f : m.cell_faces_of(c)) {
      const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
      volume[c] += sign * flux.volume[f];
      for (int q = 0; q < kQuantities; ++q) low[c][q] += sign * flux.low[f][q];
    }
  }

  std::vector<Values> result = low;
  if (order == 2) {
    // FCR (Sec. 3.6-3.7), two coefficients per face (our choice,
    // decisions.md "FCR"): theta on the mass, momentum and kinetic energy
    // corrections, phi on the internal energy's, each the lesser of its two
    // cells' (0 on an external face, which only a ghost has: a ghost's state
    // is its owner's). Bounds over C(P(c)) first, and the cells' d_c for
    // theta.
    const auto face_coefficients = [&](std::vector<double>& cell, std::vector<double>& face) {
      mesh::sync_ghost_cells(m, cell);
#pragma omp parallel for schedule(static)
      for (Index f = 0; f < faces; ++f) {
        const Index n = m.face_neighbor[f];
        if (m.external_face(f)) {
          face[f] = 0.0;
          continue;
        }
        face[f] = n == mesh::kNoCell ? cell[m.face_owner[f]]
                                     : std::min(cell[m.face_owner[f]], cell[n]);
      }
    };
    std::vector<double> d(cells, 1.0);
    std::vector<char> energy_limited(cells, 0);
    std::vector<double> e_lo(cells), e_hi(cells);
#pragma omp parallel for schedule(static)
    for (Index c = 0; c < cells; ++c) {
      double r_lo = rho[c][kMass], r_hi = r_lo;
      e_lo[c] = e_hi[c] = rho[c][kInternal];
      for (const Index n : nbr[c]) {
        r_lo = std::min(r_lo, rho[n][kMass]);
        r_hi = std::max(r_hi, rho[n][kMass]);
        e_lo[c] = std::min(e_lo[c], rho[n][kInternal]);
        e_hi[c] = std::max(e_hi[c], rho[n][kInternal]);
      }
      // Density, whatever the neighbors' coefficients: the incoming and
      // outgoing corrections separately.
      double in = 0.0, out = 0.0;
      Values delta{};
      for (const Index f : m.cell_faces_of(c)) {
        const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
        const double dm = sign * flux.correction[f][kMass];
        if (dm > 0.0) in += dm;
        if (dm < 0.0) out -= dm;
        for (int q = 0; q < kQuantities; ++q) delta[q] += sign * flux.correction[f][q];
      }
      const Values& L = low[c];
      const double V = volume[c];
      // Each bound is widened by round-off (kBoundRoundoff of its scale):
      // where a quantity is uniform its bound is met only to round-off, and
      // the coefficient would follow the round-off's sign (across a contact,
      // where the pressure and so rho eps are uniform, d would be 0 or 1 at
      // random).
      const double r_tol = kBoundRoundoff * r_hi * V;
      double dc = 1.0;
      if (in > 0.0) dc = std::min(dc, std::max(0.0, (r_hi * V - L[kMass] + r_tol) / in));
      if (out > 0.0) dc = std::min(dc, std::max(0.0, (L[kMass] - r_lo * V + r_tol) / out));
      // The corrected internal energy (Eq. 17) is E + H, H = K - |P|^2 / 2m
      // the kinetic energy the momentum projection loses. Eq. 18's lower
      // bound with E at first order, the same d on all the cell's faces:
      // m(d) (E_L + K(d)) - |P(d)|^2 / 2 - e_lo m(d) V, quadratic in d. It
      // holds at d = 0 (H >= 0 at first order, Ref. [40]), so a0 < 0 is
      // beyond round-off only if something else is wrong (d = 0 then); it
      // binds only where H alone breaks the bound, which phi cannot mend.
      const Vec3 PL = {L[kMomentumX], L[kMomentumY], L[kMomentumZ]};
      const Vec3 dP = {delta[kMomentumX], delta[kMomentumY], delta[kMomentumZ]};
      const double EL = L[kInternal] + L[kKinetic];
      const double c0 = L[kMass] * EL - 0.5 * dot(PL, PL);
      const double c1 = L[kMass] * delta[kKinetic] + delta[kMass] * EL - dot(PL, dP);
      const double c2 = delta[kMass] * delta[kKinetic] - 0.5 * dot(dP, dP);
      const double e_tol = kBoundRoundoff * std::abs(e_hi[c]) * L[kMass] * V;
      const double a0 = c0 - e_lo[c] * L[kMass] * V + e_tol;
      const double a1 = c1 - e_lo[c] * delta[kMass] * V;
      const double de = a0 < 0.0 ? 0.0 : first_crossing(c2, a1, a0);
      if (de < dc) {
        dc = de;
        energy_limited[c] = 1;
      }
      d[c] = dc;
    }

    // theta, and each cell's H with it. Eq. 18's bound above was set with
    // all the cell's faces at d_c: a cell that the lesser coefficients of
    // its neighbors put below it gets d_c = 0, until none does (a safety
    // net; the density bounds hold for any coefficients up to d_c). A
    // ghost's bounds reach beyond this rank's cells: its coefficient is its
    // owner's, each round, and only this rank's cells are judged, over all
    // ranks.
    const mesh::Interval owned = m.owned_cells();
    std::vector<double> theta(faces), phi(faces), heat(cells);
    long zeroed = 0;
    for (;;) {
      face_coefficients(d, theta);
      long violations = 0;
#pragma omp parallel for schedule(static) reduction(+ : violations)
      for (Index c = 0; c < cells; ++c) {
        Values& r = result[c];
        r = low[c];
        for (const Index f : m.cell_faces_of(c)) {
          const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
          for (int q = 0; q < kQuantities; ++q) {
            if (q != kInternal) r[q] += sign * theta[f] * flux.correction[f][q];
          }
        }
        const Vec3 P = {r[kMomentumX], r[kMomentumY], r[kMomentumZ]};
        heat[c] = r[kKinetic] - 0.5 * dot(P, P) / r[kMass];
        if (d[c] == 0.0 || c < owned.first || c >= owned.last) continue;
        // Wider than the bound's own round-off band: a cell whose d is the
        // root of its quadratic sits on that band's edge, and must not be
        // zeroed by round-off (which differs between mirror cells).
        const double tol = 10.0 * kBoundRoundoff * std::abs(e_hi[c]) * volume[c];
        if (r[kInternal] + heat[c] < e_lo[c] * volume[c] - tol) {
          d[c] = 0.0;
          ++violations;
        }
      }
      const long all = mesh::global_sum(m, violations);
      if (all == 0) break;
      zeroed += all;
    }

    // phi: the internal energy E within its own bounds, whatever the
    // neighbors' coefficients (its incoming and outgoing corrections
    // separately, as the density's). Above, E at most the stencil's maximum
    // (Eq. 16's form): first order always meets it, while E + H need not
    // (H heats the cell), and H is left unbounded above, as at first order.
    // Below, E + H at least the minimum (Eq. 18), H as theta left it. Each
    // bound's margin and slope are internal energies, so phi moves E by the
    // round-off its inputs move by.
    std::vector<double> g(cells, 1.0);
#pragma omp parallel for schedule(static)
    for (Index c = 0; c < cells; ++c) {
      double in = 0.0, out = 0.0;
      for (const Index f : m.cell_faces_of(c)) {
        const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
        const double de = sign * flux.correction[f][kInternal];
        if (de > 0.0) in += de;
        if (de < 0.0) out -= de;
      }
      const double EL = low[c][kInternal];
      const double V = volume[c];
      const double e_tol = kBoundRoundoff * std::abs(e_hi[c]) * V;
      double gc = 1.0;
      if (in > 0.0) gc = std::min(gc, std::max(0.0, (e_hi[c] * V - EL + e_tol) / in));
      if (out > 0.0) {
        gc = std::min(gc, std::max(0.0, (EL + heat[c] - e_lo[c] * V + e_tol) / out));
      }
      g[c] = gc;
    }
    face_coefficients(g, phi);
#pragma omp parallel for schedule(static)
    for (Index c = 0; c < cells; ++c) {
      for (const Index f : m.cell_faces_of(c)) {
        const double sign = m.face_owner[f] == c ? 1.0 : -1.0;
        result[c][kInternal] += sign * phi[f] * flux.correction[f][kInternal];
      }
    }

    // Counted once over all ranks: each face by its owner's rank, each cell
    // by its own.
    long limited = 0, bound = 0;
#pragma omp parallel for schedule(static) reduction(+ : limited)
    for (Index f = 0; f < faces; ++f) {
      if (m.external_face(f) || !m.owns_cell(m.face_owner[f])) continue;
      const Values& corr = flux.correction[f];
      bool moves = false;
      for (int q = 0; q < kQuantities; ++q) moves = moves || (q != kInternal && corr[q] != 0.0);
      limited += (theta[f] < 1.0 && moves) || (phi[f] < 1.0 && corr[kInternal] != 0.0);
    }
#pragma omp parallel for schedule(static) reduction(+ : bound)
    for (Index c = owned.first; c < owned.last; ++c) bound += energy_limited[c];
    stats.limited_faces += mesh::global_sum(m, limited);
    stats.energy_limited_cells += mesh::global_sum(m, bound);
    stats.zeroed_cells += zeroed;
  }

  // The new state (Eq. 17: E_corr + |P|^2 / (2 m) = E + K); a ghost's is its
  // owner's (some of its faces are external).
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < cells; ++c) {
    const Values& r = result[c];
    s.mass[c] = r[kMass];
    s.vel_x[c] = r[kMomentumX] / r[kMass];
    s.vel_y[c] = r[kMomentumY] / r[kMass];
    s.vel_z[c] = r[kMomentumZ] / r[kMass];
    s.total_energy[c] = (r[kInternal] + r[kKinetic]) / r[kMass];
  }
  lagrangian::sync_ghost_state(s);
  s.mesh.node_x = to.x;
  s.mesh.node_y = to.y;
  s.mesh.node_z = to.z;
}

}  // namespace

Positions positions(const mesh::Mesh& m) { return {m.node_x, m.node_y, m.node_z}; }

CellGeometry cell_geometry(const mesh::Mesh& m) {
  const std::vector<Vec3> centers = face_centers(m);
  CellGeometry g;
  g.volume.resize(m.num_cells());
  g.centroid.resize(m.num_cells());
#pragma omp parallel for schedule(static)
  for (Index c = 0; c < m.num_cells(); ++c) {
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    Vec3 o = {0.0, 0.0, 0.0};
    for (const Index p : nodes) {
      const Vec3 x = node(m, p);
      for (int d = 0; d < 3; ++d) o[d] += x[d];
    }
    for (int d = 0; d < 3; ++d) o[d] /= nodes.size();
    double v6 = 0.0;
    Vec3 moment = {0.0, 0.0, 0.0};
    for (Index j = m.cell_face_offset[c]; j < m.cell_face_offset[c + 1]; ++j) {
      const Vec3& center = centers[m.cell_faces[j]];
      const mesh::Interval corners = m.cell_face_corners_of(j);
      for (Index e = corners.first; e < corners.last; ++e) {
        const Index next = e + 1 < corners.last ? e + 1 : corners.first;
        const Vec3 a = node(m, m.cell_nodes[m.cell_face_corners[e]]);
        const Vec3 b = node(m, m.cell_nodes[m.cell_face_corners[next]]);
        const double t6 = volume6(o, a, b, center);
        v6 += t6;
        for (int d = 0; d < 3; ++d) moment[d] += t6 * (a[d] + b[d] + center[d] - 3.0 * o[d]);
      }
    }
    g.volume[c] = v6 / 6.0;
    for (int d = 0; d < 3; ++d) g.centroid[c][d] = o[d] + moment[d] / (4.0 * v6);
  }
  return g;
}

std::vector<double> swept_volumes(const mesh::Mesh& m, const Positions& to) {
  std::vector<double> swept(m.face_nodes.size());
#pragma omp parallel for schedule(static)
  for (Index f = 0; f < m.num_faces(); ++f) {
    const mesh::IndexRange fn = m.face_nodes_of(f);
    // A face none of whose nodes move sweeps nothing: exactly, not the
    // round-off of the formula's cancellation, which its donor would have to
    // fit (a cell the flow left non-star, untouched by a regrid).
    if (std::all_of(fn.begin(), fn.end(), [&](Index p) { return node(m, p) == node(to, p); })) {
      continue;
    }
    const Vec3 c0 = face_center(m, m, f);
    const Vec3 c1 = face_center(m, to, f);
    for (Index k = 0; k < fn.size(); ++k) {
      const Index p = fn[k], q = fn[(k + 1) % fn.size()];
      swept[m.face_node_offset[f] + k] =
          swept_triangle(node(m, p), node(m, q), c0, node(to, p), node(to, q), c1);
    }
  }
  return swept;
}

std::vector<Vec3> least_squares_gradients(const mesh::Mesh& m, const bc::BoundarySet& bcs,
                                          const std::vector<double>& value,
                                          const lagrangian::NodeNeighborhoods& neighborhoods) {
  std::vector<std::array<double, 1>> v(value.size());
  for (std::size_t c = 0; c < value.size(); ++c) v[c][0] = value[c];
  const Walls walls = find_walls(m, bcs);
  const auto g = lsq_gradients(m, &walls, cell_geometry(m).centroid, v, -1, neighborhoods);
  std::vector<Vec3> result(g.size());
  for (std::size_t c = 0; c < g.size(); ++c) result[c] = g[c][0];
  return result;
}

std::vector<lagrangian::Mat3> least_squares_gradients(
    const mesh::Mesh& m, const bc::BoundarySet& bcs, const std::vector<Vec3>& value,
    const lagrangian::NodeNeighborhoods& neighborhoods) {
  const Walls walls = find_walls(m, bcs);
  return lsq_gradients(m, &walls, cell_geometry(m).centroid, value, 0, neighborhoods);
}

Reconstruction reconstruct(const lagrangian::HydroState& s, const bc::BoundarySet& bcs, int order,
                           const lagrangian::NodeNeighborhoods& neighborhoods) {
  if (order != 1 && order != 2) {
    throw std::invalid_argument("reconstruct: order must be 1 or 2, not " + std::to_string(order));
  }
  Reconstruction r;
  r.geometry = cell_geometry(s.mesh);
  CellValues values = cell_values(s, r.geometry.volume);
  r.total = std::move(values.total);
  r.per_volume = std::move(values.per_volume);
  if (order == 2) {
    r.gradient = limited_gradients(s.mesh, bcs, r.geometry, r.per_volume, neighborhoods);
  }
  return r;
}

RemapStats remap(lagrangian::HydroState& s, const Positions& to, const bc::BoundarySet& bcs,
                 int order, const lagrangian::NodeNeighborhoods& neighborhoods) {
  if (order != 1 && order != 2) {
    throw std::invalid_argument("remap: order must be 1 or 2, not " + std::to_string(order));
  }
  const auto nodes = static_cast<std::size_t>(s.mesh.num_nodes());
  if (to.x.size() != nodes || to.y.size() != nodes || to.z.size() != nodes) {
    throw std::invalid_argument("remap: target positions are not one per node");
  }
  const Positions from = positions(s.mesh);
  // Positions a fraction f of the way, `to` itself at f = 1.
  const auto along = [&](double f) {
    if (f == 1.0) return to;
    Positions x = from;
    for (std::size_t p = 0; p < nodes; ++p) {
      x.x[p] += f * (to.x[p] - from.x[p]);
      x.y[p] += f * (to.y[p] - from.y[p]);
      x.z[p] += f * (to.z[p] - from.z[p]);
    }
    return x;
  };

  RemapStats stats;
  double done = 0.0, step = 1.0;
  int halvings = 0;
  while (done < 1.0) {
    const double next = std::min(1.0, done + step);
    const Positions target = along(next);
    const std::vector<double> swept = swept_volumes(s.mesh, target);
    const std::vector<Vec3> centers = face_centers(s.mesh);
    const CellGeometry geom = cell_geometry(s.mesh);
    if (!move_fits(s.mesh, bcs, swept, centers, geom.centroid)) {
      if (++halvings > kMaxHalvings) {
        throw std::runtime_error(
            "remap: a swept volume exceeds its donor's tetrahedron at 1/" +
            std::to_string(1 << kMaxHalvings) + " of the move (a tangled or non-star cell?)");
      }
      step *= 0.5;
      continue;
    }
    remap_once(s, target, bcs, order, neighborhoods, swept, centers, geom, stats);
    ++stats.substeps;
    done = next;
  }
  return stats;
}

}  // namespace hydro::remap
