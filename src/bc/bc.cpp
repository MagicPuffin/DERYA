#include "bc.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace hydro::bc {

namespace {

// A face normal whose component orthogonal to the walls already found at a
// node is shorter than this is coplanar with them (the unit normals of faces
// on one planar wall agree to round-off).
constexpr double kCoplanarTol = 1e-8;

double dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Appends the unit vector n to the orthonormal basis if it is independent of
// it, with the constraint V . n = value carried along by Gram-Schmidt:
// V . e = (value - sum_k (n . e_k) values_k) / |n - sum_k (n . e_k) e_k|.
void add_if_independent(const Vec3& n, double value, WallNormals& basis,
                        std::array<double, 3>& values) {
  Vec3 w = n;
  for (std::size_t k = 0; k < basis.size(); ++k) {
    const double c = dot(n, basis[k]);
    for (int d = 0; d < 3; ++d) w[d] -= c * basis[k][d];
    value -= c * values[k];
  }
  const double norm = std::sqrt(dot(w, w));
  // A basis of three leaves w at round-off, never a fourth vector.
  if (norm <= kCoplanarTol || basis.size() == 3) return;
  values[basis.size()] = value / norm;
  basis.push_back({w[0] / norm, w[1] / norm, w[2] / norm});
}

}  // namespace

Boundary pressure_boundary(double p) {
  Boundary b(BoundaryType::Pressure);
  b.pressure = p;
  return b;
}

Boundary pressure_boundary(PressureLaw law) {
  Boundary b(BoundaryType::Pressure);
  b.pressure_law = std::move(law);
  return b;
}

PressureLaw kidder_pressure(double p0, double t_focus, double gamma) {
  const double exponent = -gamma / (gamma - 1.0);  // of h^2
  return [p0, t_focus, exponent](double t) {
    const double tau = t / t_focus;
    const double h2 = 1.0 - tau * tau;
    if (!(h2 > 0.0)) {
      std::ostringstream msg;
      msg << "kidder_pressure: t = " << t << " is not before t_focus = " << t_focus;
      throw std::runtime_error(msg.str());
    }
    return p0 * std::pow(h2, exponent);
  };
}

BoundarySet at_time(const BoundarySet& bcs, double t) {
  BoundarySet result = bcs;
  for (Boundary& b : result) {
    if (b.type != BoundaryType::Pressure || !b.pressure_law) continue;
    b.pressure = b.pressure_law(t);
    b.pressure_law = nullptr;
  }
  return result;
}

void apply_pressure_bcs(const mesh::Mesh& m, const BoundarySet& bcs,
                        const std::vector<double>& cell_pressure,
                        std::vector<Vec3>& B) {
  apply_pressure_forces(pressure_bc_forces(m, bcs, cell_pressure), B);
}

std::vector<PressureForce> pressure_bc_forces(const mesh::Mesh& m, const BoundarySet& bcs,
                                              const std::vector<double>& cell_pressure) {
  for (const Boundary& b : bcs) {
    if (b.type == BoundaryType::Pressure && b.pressure_law) {
      throw std::logic_error(
          "apply_pressure_bcs: a pressure law not evaluated at the stage time (bc::at_time)");
    }
  }
  std::vector<PressureForce> forces;
  std::vector<Vec3> vecs;
  for (mesh::Index f = 0; f < m.num_faces(); ++f) {
    const int side = m.face_boundary[f];
    if (side == mesh::kInteriorFace) continue;
    const BoundaryType type = bcs[side].type;
    if (type != BoundaryType::Outflow && type != BoundaryType::Pressure) continue;
    const double p_star =
        type == BoundaryType::Outflow ? cell_pressure[m.face_owner[f]] : bcs[side].pressure;
    const mesh::IndexRange nodes = m.face_nodes_of(f);
    vecs.resize(nodes.size());
    mesh::face_area_vectors(m, f, vecs.data());
    for (mesh::Index n = 0; n < nodes.size(); ++n) {
      PressureForce& pf = forces.emplace_back();
      pf.node = nodes[n];
      for (int d = 0; d < 3; ++d) pf.force[d] = p_star * vecs[n][d];
    }
  }
  return forces;
}

void apply_pressure_forces(const std::vector<PressureForce>& forces, std::vector<Vec3>& B) {
  for (const PressureForce& pf : forces) {
    Vec3& b = B[pf.node];
    for (int d = 0; d < 3; ++d) b[d] -= pf.force[d];
  }
}

WallConstraints wall_constraints(const mesh::Mesh& m, const BoundarySet& bcs) {
  WallConstraints walls;
  walls.normals.resize(m.num_nodes());
  walls.velocity.assign(m.num_nodes(), Vec3{0.0, 0.0, 0.0});
  // Per node, V . e_k for the basis vectors e_k in walls.normals.
  std::vector<std::array<double, 3>> values(m.num_nodes());
  std::vector<Vec3> vecs;
  for (mesh::Index f = 0; f < m.num_faces(); ++f) {
    const int side = m.face_boundary[f];
    if (side == mesh::kInteriorFace) continue;
    const BoundaryType type = bcs[side].type;
    if (type == BoundaryType::Outflow || type == BoundaryType::Pressure) continue;
    vecs.resize(m.face_nodes_of(f).size());
    mesh::face_area_vectors(m, f, vecs.data());
    Vec3 normal = {0.0, 0.0, 0.0};
    for (const Vec3& v : vecs) {
      for (int d = 0; d < 3; ++d) normal[d] += v[d];
    }
    const double norm = std::sqrt(dot(normal, normal));
    // A zero-area face (the x_min side of a polar mesh on the axis) has no
    // normal and constrains nothing; its nodes get their walls elsewhere.
    if (norm == 0.0) continue;
    for (int d = 0; d < 3; ++d) normal[d] /= norm;
    const double value =
        bcs[side].type == BoundaryType::Piston ? dot(bcs[side].velocity, normal) : 0.0;
    for (const mesh::Index p : m.face_nodes_of(f)) {
      add_if_independent(normal, value, walls.normals[p], values[p]);
    }
  }
  for (mesh::Index p = 0; p < m.num_nodes(); ++p) {
    for (std::size_t k = 0; k < walls.normals[p].size(); ++k) {
      for (int d = 0; d < 3; ++d) walls.velocity[p][d] += values[p][k] * walls.normals[p][k][d];
    }
  }
  return walls;
}

std::vector<WallNormals> wall_normals(const mesh::Mesh& m, const BoundarySet& bcs) {
  return wall_constraints(m, bcs).normals;
}

Vec3 solve_nodal_velocity(const Mat3& M, const Vec3& B, const WallNormals& walls) {
  return solve_tangential(M, B, wall_basis(walls));
}

WallBasis wall_basis(const WallNormals& walls) {
  // Complete the walls to an orthonormal basis of R^3, greedily taking the
  // coordinate axis with the largest part orthogonal to what is there; the
  // added vectors span the tangent space T.
  std::array<Vec3, 3> basis{};
  const int num_walls = static_cast<int>(walls.size());
  for (int i = 0; i < num_walls; ++i) basis[i] = walls[i];
  for (int size = num_walls; size < 3; ++size) {
    Vec3 best{};
    double best_norm = -1.0;
    for (int a = 0; a < 3; ++a) {
      Vec3 w = {0.0, 0.0, 0.0};
      w[a] = 1.0;
      // The part of the axis orthogonal to basis[0..size).
      for (int e = 0; e < size; ++e) {
        const double c = dot(w, basis[e]);
        for (int d = 0; d < 3; ++d) w[d] -= c * basis[e][d];
      }
      const double norm = std::sqrt(dot(w, w));
      if (norm > best_norm) {
        best = w;
        best_norm = norm;
      }
    }
    basis[size] = {best[0] / best_norm, best[1] / best_norm, best[2] / best_norm};
  }
  WallBasis result;
  result.vectors = basis;
  result.walls = num_walls;
  return result;
}

Vec3 solve_tangential(const Mat3& M, const Vec3& B, const WallBasis& basis) {
  const Vec3* T = basis.vectors.data() + basis.walls;
  const int k = 3 - basis.walls;

  // Reduced SPD system (T^T M T) x = T^T B, solved by Gaussian elimination.
  double A[3][3];
  double r[3];
  for (int i = 0; i < k; ++i) {
    Vec3 MTi;
    for (int d = 0; d < 3; ++d) MTi[d] = dot(M[d], T[i]);
    for (int j = 0; j < k; ++j) A[j][i] = dot(T[j], MTi);
    r[i] = dot(T[i], B);
  }
  for (int i = 0; i < k; ++i) {
    for (int j = i + 1; j < k; ++j) {
      const double factor = A[j][i] / A[i][i];
      for (int l = i; l < k; ++l) A[j][l] -= factor * A[i][l];
      r[j] -= factor * r[i];
    }
  }
  double x[3];
  for (int i = k - 1; i >= 0; --i) {
    double s = r[i];
    for (int l = i + 1; l < k; ++l) s -= A[i][l] * x[l];
    x[i] = s / A[i][i];
  }

  Vec3 V = {0.0, 0.0, 0.0};
  for (int i = 0; i < k; ++i) {
    for (int d = 0; d < 3; ++d) V[d] += x[i] * T[i][d];
  }
  return V;
}

}  // namespace hydro::bc
