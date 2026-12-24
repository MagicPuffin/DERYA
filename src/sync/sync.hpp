#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace hydro::sync {

// The MPI-aware layer (decisions.md, "Parallelism"): every communication
// between ranks above the p4est wrapper (src/forest/) goes through here, on
// MPI_COMM_WORLD. Built without MPI (ENABLE_MPI=OFF) there is one rank and
// every operation is the identity. No function here may be called from
// inside an OpenMP parallel region.
//
// Bit-identity with one rank (decisions.md, "Ordering", rule 3): the only
// floating-point reductions are min and max, exact in any order. Sums of
// doubles are done in global order on gathered values (all_gather), never by
// MPI_SUM. The numerical code calls these through mesh.hpp's wrappers, which
// scope them to a mesh's ranks (none for a mesh with no partition).

// MPI for the program's lifetime: the first Session initializes it (thread
// level funneled: OpenMP threads never call MPI) unless something else did,
// and finalizes it when it ends if it initialized it. A program that runs
// the forest must hold one before its first p4est call (hydro_run's main,
// the test mains). Without MPI it does nothing.
class Session {
 public:
  Session(int* argc, char*** argv);
  ~Session();
  Session(const Session&) = delete;
  Session& operator=(const Session&) = delete;

 private:
  bool finalize_ = false;
};

// This rank and the number of ranks (0 and 1 without MPI, or before MPI is
// initialized).
int rank();
int size();

enum class ReduceOp { Min, Max };

// The min or max of one value over all ranks.
double global_reduce(double local, ReduceOp op);
// The same for count values at once, element by element (one message).
void global_reduce(double* values, int count, ReduceOp op);
// The sum of integer counts over all ranks (exact).
long global_sum(long local);
// Whether any rank passes true.
bool global_any(bool local);
// The largest of an integer over all ranks.
long global_max(long local);

// Collective failure (decisions.md, "Parallelism"): a check that fails on
// some ranks must fail on all of them, with one message, or the ranks that
// pass would wait forever at their next collective call. Each rank passes
// the key of its first failure (a global index, so that the run fails where
// one rank would have: at the lowest), or kNoFailure, and its message for it;
// every rank gets the message of the lowest key, or nothing if no rank
// failed.
inline constexpr std::int64_t kNoFailure = INT64_MAX;
std::optional<std::string> first_failure(std::int64_t key, const std::string& message);

// For an exception that reached the top of a program on this rank: returns
// if every rank has one too within a minute (a collective failure, every
// rank throwing at the same point, which the checks of the run make them
// do), else aborts every rank (MPI_Abort), since a rank waiting at a
// collective call would never return. Nothing on one rank.
void after_error();

// Runs f, which must make no collective call. If it throws std::exception
// on any rank, every rank throws std::runtime_error with the message of the
// lowest rank that failed (each rank's f covering its owned cells in local
// order, the lowest failure is the one a single rank meets first). On one
// rank, f's own exception passes through.
void collectively(const std::function<void()>& f);

// An exchange plan for one kind of entity (cells or nodes) between ranks:
// per neighbor rank, the local indices this rank sends from (entities it
// owns that the neighbor holds as ghosts) and the local indices it receives
// into (its ghosts that the neighbor owns), in matching order. Empty on one
// rank.
struct Halo {
  std::vector<int> ranks;  // ascending
  std::vector<int> send_offset = {0};
  std::vector<int> send;
  std::vector<int> recv_offset = {0};
  std::vector<int> recv;
  bool empty() const { return ranks.empty(); }
};

// A halo from requests: ghost[i] is a local index this rank receives into,
// owner[i] the rank that owns it and key[i] what that rank's resolve turns
// into the local index it sends from. Collective; resolve is called on the
// owner, for the keys others sent it, in the order of their ghost lists.
using HaloKey = std::array<std::int64_t, 2>;
Halo make_halo(const std::vector<int>& ghost, const std::vector<int>& owner,
               const std::vector<HaloKey>& key, const std::function<int(const HaloKey&)>& resolve);

namespace detail {
void exchange(const Halo& halo, unsigned char* data, std::size_t bytes);
void exchange_reverse_or(const Halo& halo, unsigned char* data);
std::vector<unsigned char> all_gather(const unsigned char* data, std::size_t bytes);
std::vector<unsigned char> gather(const unsigned char* data, std::size_t bytes);
void broadcast(unsigned char* data, std::size_t bytes, int root);
}  // namespace detail

// Overwrites each ghost's value with its owner's: values holds one T per
// local entity of the halo's kind.
template <class T>
void sync_ghosts(const Halo& halo, std::vector<T>& values) {
  static_assert(std::is_trivially_copyable_v<T>, "sync_ghosts copies bytes");
  if (halo.empty()) return;
  detail::exchange(halo, reinterpret_cast<unsigned char*>(values.data()), sizeof(T));
}

// The reverse, for flags: each owner's flag becomes the OR of its own and
// those of its ghost copies (a rank flagging an entity it holds as a ghost
// tells its owner).
inline void ghosts_to_owners_or(const Halo& halo, std::vector<char>& flags) {
  if (halo.empty()) return;
  detail::exchange_reverse_or(halo, reinterpret_cast<unsigned char*>(flags.data()));
}

// Every rank's values concatenated in rank order (global order, when each
// rank passes its owned entities in local order), on every rank.
template <class T>
std::vector<T> all_gather(const std::vector<T>& local) {
  static_assert(std::is_trivially_copyable_v<T>, "all_gather copies bytes");
  if (size() == 1) return local;
  const std::vector<unsigned char> bytes = detail::all_gather(
      reinterpret_cast<const unsigned char*>(local.data()), local.size() * sizeof(T));
  std::vector<T> all(bytes.size() / sizeof(T));
  if (!all.empty()) std::memcpy(all.data(), bytes.data(), bytes.size());
  return all;
}

// The same on rank 0 only (empty elsewhere).
template <class T>
std::vector<T> gather(const std::vector<T>& local) {
  static_assert(std::is_trivially_copyable_v<T>, "gather copies bytes");
  if (size() == 1) return local;
  const std::vector<unsigned char> bytes = detail::gather(
      reinterpret_cast<const unsigned char*>(local.data()), local.size() * sizeof(T));
  std::vector<T> all(bytes.size() / sizeof(T));
  if (!all.empty()) std::memcpy(all.data(), bytes.data(), bytes.size());
  return all;
}

// root's value, on every rank.
template <class T>
void broadcast(T& value, int root = 0) {
  static_assert(std::is_trivially_copyable_v<T>, "broadcast copies bytes");
  if (size() == 1) return;
  detail::broadcast(reinterpret_cast<unsigned char*>(&value), sizeof(T), root);
}
std::string broadcast(const std::string& value, int root = 0);

}  // namespace hydro::sync
