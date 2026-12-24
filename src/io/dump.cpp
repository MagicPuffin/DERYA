#include "dump.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "sync.hpp"

namespace hydro::io {

using mesh::Index;

void write_dump(const std::string& path, const lagrangian::HydroState& s,
                const eos::EOS& eos, double t, long steps) {
  const mesh::Mesh& m = s.mesh;
  const auto faces = lagrangian::cell_face_vectors(m);
  const auto thermo = lagrangian::cell_thermo(s, faces, eos);
  // This rank's cells and nodes (mesh::Partition), in local order, which is
  // their global order; then every rank's, on rank 0, in rank order.
  enum { kX, kY, kZ, kVolume, kMass, kDensity, kVx, kVy, kVz, kPressure, kEps, kFields };
  std::vector<std::array<double, kFields>> mine;
  for (const Index c : m.owned_cells()) {
    std::array<double, kFields> v{};
    const mesh::IndexRange nodes = m.cell_nodes_of(c);
    for (const Index p : nodes) {
      v[kX] += m.node_x[p] / nodes.size();
      v[kY] += m.node_y[p] / nodes.size();
      v[kZ] += m.node_z[p] / nodes.size();
    }
    v[kVolume] = lagrangian::cell_volume(m, c, faces);
    v[kMass] = s.mass[c];
    v[kDensity] = thermo.density[c];
    v[kVx] = s.vel_x[c];
    v[kVy] = s.vel_y[c];
    v[kVz] = s.vel_z[c];
    v[kPressure] = thermo.pressure[c];
    v[kEps] = s.total_energy[c] - 0.5 * (s.vel_x[c] * s.vel_x[c] + s.vel_y[c] * s.vel_y[c] +
                                         s.vel_z[c] * s.vel_z[c]);
    mine.push_back(v);
  }
  std::vector<std::array<double, 3>> my_nodes;
  for (Index p = 0; p < m.num_nodes(); ++p) {
    if (m.owns_node(p)) my_nodes.push_back({m.node_x[p], m.node_y[p], m.node_z[p]});
  }
  const auto cells = mesh::gather(m, mine);
  const auto nodes = mesh::gather(m, my_nodes);
  std::string error;
  if (!m.partition || sync::rank() == 0) {
    const auto column = [&](int field) {
      std::vector<double> v(cells.size());
      for (std::size_t c = 0; c < cells.size(); ++c) v[c] = cells[c][field];
      return v;
    };
    const auto coordinate = [&](int d) {
      std::vector<double> v(nodes.size());
      for (std::size_t p = 0; p < nodes.size(); ++p) v[p] = nodes[p][d];
      return v;
    };
    nlohmann::json j;
    j["format"] = "hydro-dump-0";
    j["t"] = t;
    j["steps"] = steps;
    j["cells"] = {
        {"centroid_x", column(kX)},
        {"centroid_y", column(kY)},
        {"centroid_z", column(kZ)},
        {"volume", column(kVolume)},
        {"mass", column(kMass)},
        {"density", column(kDensity)},
        {"velocity_x", column(kVx)},
        {"velocity_y", column(kVy)},
        {"velocity_z", column(kVz)},
        {"pressure", column(kPressure)},
        {"internal_energy", column(kEps)},
    };
    j["nodes"] = {{"x", coordinate(0)}, {"y", coordinate(1)}, {"z", coordinate(2)}};

    std::ofstream out(path);
    if (!out) {
      error = "dump: cannot open " + path + " for writing";
    } else {
      out << j.dump() << '\n';
      if (!out) error = "dump: failed writing " + path;
    }
  }
  const std::optional<std::string> failure =
      mesh::first_failure(m, error.empty() ? sync::kNoFailure : 0, error);
  if (failure) throw std::runtime_error(*failure);
}

}  // namespace hydro::io
