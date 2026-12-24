#include "sync.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <limits>
#include <stdexcept>
#include <thread>
#include <utility>

#ifdef HYDRO_MPI
#include <mpi.h>
#endif

namespace hydro::sync {

#ifdef HYDRO_MPI

namespace {

// The tag of every point-to-point message: exchanges are matched pairwise in
// program order, which MPI keeps between two ranks on one tag.
constexpr int kTag = 4040;

// A copy of MPI_COMM_WORLD for after_error's barrier alone, so that it
// cannot match a collective call another rank is waiting in.
MPI_Comm error_comm = MPI_COMM_NULL;

bool mpi_ready() {
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  return initialized && !finalized;
}

void check(int status, const char* what) {
  if (status != MPI_SUCCESS) throw std::runtime_error(std::string("MPI: ") + what + " failed");
}

}  // namespace

Session::Session(int* argc, char*** argv) {
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized) {
    int provided = 0;
    check(MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided), "MPI_Init_thread");
    finalize_ = true;
  }
  if (error_comm == MPI_COMM_NULL) MPI_Comm_dup(MPI_COMM_WORLD, &error_comm);
}

Session::~Session() {
  if (!finalize_ || !mpi_ready()) return;
  if (error_comm != MPI_COMM_NULL) MPI_Comm_free(&error_comm);
  MPI_Finalize();
}

void after_error() {
  if (size() == 1 || error_comm == MPI_COMM_NULL) return;
  MPI_Request request;
  MPI_Ibarrier(error_comm, &request);
  const auto give_up = std::chrono::steady_clock::now() + std::chrono::seconds(60);
  for (;;) {
    int done = 0;
    MPI_Test(&request, &done, MPI_STATUS_IGNORE);
    if (done) return;
    if (std::chrono::steady_clock::now() > give_up) MPI_Abort(MPI_COMM_WORLD, 1);
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
}

int rank() {
  if (!mpi_ready()) return 0;
  int r = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &r);
  return r;
}

int size() {
  if (!mpi_ready()) return 1;
  int s = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &s);
  return s;
}

void global_reduce(double* values, int count, ReduceOp op) {
  if (size() == 1) return;
  check(MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE,
                      op == ReduceOp::Min ? MPI_MIN : MPI_MAX, MPI_COMM_WORLD),
        "MPI_Allreduce");
}

long global_sum(long local) {
  if (size() == 1) return local;
  check(MPI_Allreduce(MPI_IN_PLACE, &local, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD),
        "MPI_Allreduce");
  return local;
}

long global_max(long local) {
  if (size() == 1) return local;
  check(MPI_Allreduce(MPI_IN_PLACE, &local, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD),
        "MPI_Allreduce");
  return local;
}

bool global_any(bool local) {
  if (size() == 1) return local;
  int flag = local ? 1 : 0;
  check(MPI_Allreduce(MPI_IN_PLACE, &flag, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD), "MPI_Allreduce");
  return flag != 0;
}

std::optional<std::string> first_failure(std::int64_t key, const std::string& message) {
  if (size() == 1) {
    if (key == kNoFailure) return std::nullopt;
    return message;
  }
  // The lowest key, and the lowest rank holding it, then that rank's message.
  struct {
    long key;
    int rank;
  } mine{static_cast<long>(key), rank()}, lowest{};
  static_assert(sizeof(long) == sizeof(std::int64_t), "MPI_LONG_INT carries the 64-bit key");
  check(MPI_Allreduce(&mine, &lowest, 1, MPI_LONG_INT, MPI_MINLOC, MPI_COMM_WORLD),
        "MPI_Allreduce");
  if (lowest.key == static_cast<long>(kNoFailure)) return std::nullopt;
  return broadcast(message, lowest.rank);
}

std::string broadcast(const std::string& value, int root) {
  if (size() == 1) return value;
  unsigned long length = value.size();
  check(MPI_Bcast(&length, 1, MPI_UNSIGNED_LONG, root, MPI_COMM_WORLD), "MPI_Bcast");
  std::string result = rank() == root ? value : std::string(length, '\0');
  if (length > 0) {
    check(MPI_Bcast(result.data(), static_cast<int>(length), MPI_CHAR, root, MPI_COMM_WORLD),
          "MPI_Bcast");
  }
  return result;
}

Halo make_halo(const std::vector<int>& ghost, const std::vector<int>& owner,
               const std::vector<HaloKey>& key, const std::function<int(const HaloKey&)>& resolve) {
  const int p = size();
  Halo halo;
  if (p == 1) return halo;
  // The requests to each owner, in the order given.
  std::vector<std::vector<std::size_t>> asked(p);
  for (std::size_t i = 0; i < ghost.size(); ++i) asked[owner[i]].push_back(i);
  std::vector<int> send_counts(p), recv_counts(p);
  for (int q = 0; q < p; ++q) send_counts[q] = static_cast<int>(asked[q].size());
  check(MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT,
                     MPI_COMM_WORLD),
        "MPI_Alltoall");
  std::vector<int> send_displs(p + 1, 0), recv_displs(p + 1, 0);
  for (int q = 0; q < p; ++q) {
    send_displs[q + 1] = send_displs[q] + send_counts[q];
    recv_displs[q + 1] = recv_displs[q] + recv_counts[q];
  }
  std::vector<std::int64_t> out(2 * static_cast<std::size_t>(send_displs[p]));
  for (int q = 0; q < p; ++q) {
    std::size_t at = 2 * static_cast<std::size_t>(send_displs[q]);
    for (const std::size_t i : asked[q]) {
      out[at++] = key[i][0];
      out[at++] = key[i][1];
    }
  }
  std::vector<std::int64_t> in(2 * static_cast<std::size_t>(recv_displs[p]));
  std::vector<int> sc(p), sd(p), rc(p), rd(p);
  for (int q = 0; q < p; ++q) {
    sc[q] = 2 * send_counts[q];
    sd[q] = 2 * send_displs[q];
    rc[q] = 2 * recv_counts[q];
    rd[q] = 2 * recv_displs[q];
  }
  check(MPI_Alltoallv(out.data(), sc.data(), sd.data(), MPI_INT64_T, in.data(), rc.data(),
                      rd.data(), MPI_INT64_T, MPI_COMM_WORLD),
        "MPI_Alltoallv");
  for (int q = 0; q < p; ++q) {
    if (send_counts[q] == 0 && recv_counts[q] == 0) continue;
    halo.ranks.push_back(q);
    // What q asked of this rank, it receives from here; what this rank asked
    // of q, q sends.
    for (int i = recv_displs[q]; i < recv_displs[q + 1]; ++i) {
      halo.send.push_back(resolve({in[2 * static_cast<std::size_t>(i)],
                                   in[2 * static_cast<std::size_t>(i) + 1]}));
    }
    halo.send_offset.push_back(static_cast<int>(halo.send.size()));
    for (const std::size_t i : asked[q]) halo.recv.push_back(ghost[i]);
    halo.recv_offset.push_back(static_cast<int>(halo.recv.size()));
  }
  return halo;
}

namespace detail {

namespace {

// Posts the halo's messages one way: from the entities in `from` to those in
// `to` (send/recv lists, or the reverse), each `bytes` long; combine merges a
// received entity into its slot.
template <class Combine>
void transfer(const Halo& halo, unsigned char* data, std::size_t bytes,
              const std::vector<int>& from_offset, const std::vector<int>& from,
              const std::vector<int>& to_offset, const std::vector<int>& to, Combine combine) {
  const std::size_t n = halo.ranks.size();
  std::vector<std::vector<unsigned char>> out(n), in(n);
  std::vector<MPI_Request> requests;
  requests.reserve(2 * n);
  for (std::size_t k = 0; k < n; ++k) {
    const int count = to_offset[k + 1] - to_offset[k];
    if (count == 0) continue;
    in[k].resize(static_cast<std::size_t>(count) * bytes);
    requests.emplace_back();
    check(MPI_Irecv(in[k].data(), static_cast<int>(in[k].size()), MPI_BYTE, halo.ranks[k], kTag,
                    MPI_COMM_WORLD, &requests.back()),
          "MPI_Irecv");
  }
  for (std::size_t k = 0; k < n; ++k) {
    const int count = from_offset[k + 1] - from_offset[k];
    if (count == 0) continue;
    out[k].resize(static_cast<std::size_t>(count) * bytes);
    for (int i = 0; i < count; ++i) {
      std::memcpy(out[k].data() + static_cast<std::size_t>(i) * bytes,
                  data + static_cast<std::size_t>(from[from_offset[k] + i]) * bytes, bytes);
    }
    requests.emplace_back();
    check(MPI_Isend(out[k].data(), static_cast<int>(out[k].size()), MPI_BYTE, halo.ranks[k],
                    kTag, MPI_COMM_WORLD, &requests.back()),
          "MPI_Isend");
  }
  check(MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE),
        "MPI_Waitall");
  for (std::size_t k = 0; k < n; ++k) {
    const int count = to_offset[k + 1] - to_offset[k];
    for (int i = 0; i < count; ++i) {
      combine(data + static_cast<std::size_t>(to[to_offset[k] + i]) * bytes,
              in[k].data() + static_cast<std::size_t>(i) * bytes);
    }
  }
}

}  // namespace

void exchange(const Halo& halo, unsigned char* data, std::size_t bytes) {
  transfer(halo, data, bytes, halo.send_offset, halo.send, halo.recv_offset, halo.recv,
           [bytes](unsigned char* slot, const unsigned char* value) {
             std::memcpy(slot, value, bytes);
           });
}

void exchange_reverse_or(const Halo& halo, unsigned char* data) {
  transfer(halo, data, 1, halo.recv_offset, halo.recv, halo.send_offset, halo.send,
           [](unsigned char* slot, const unsigned char* value) { *slot = *slot || *value; });
}

std::vector<unsigned char> all_gather(const unsigned char* data, std::size_t bytes) {
  const int p = size();
  long long mine = static_cast<long long>(bytes);
  std::vector<long long> counts(p);
  check(MPI_Allgather(&mine, 1, MPI_LONG_LONG, counts.data(), 1, MPI_LONG_LONG, MPI_COMM_WORLD),
        "MPI_Allgather");
  std::vector<int> c(p), d(p);
  long long total = 0;
  for (int q = 0; q < p; ++q) {
    if (total > std::numeric_limits<int>::max() - counts[q]) {
      throw std::runtime_error("all_gather: more than 2 GB");
    }
    c[q] = static_cast<int>(counts[q]);
    d[q] = static_cast<int>(total);
    total += counts[q];
  }
  std::vector<unsigned char> all(static_cast<std::size_t>(total));
  check(MPI_Allgatherv(data, static_cast<int>(bytes), MPI_BYTE, all.data(), c.data(), d.data(),
                       MPI_BYTE, MPI_COMM_WORLD),
        "MPI_Allgatherv");
  return all;
}

std::vector<unsigned char> gather(const unsigned char* data, std::size_t bytes) {
  const int p = size();
  long long mine = static_cast<long long>(bytes);
  std::vector<long long> counts(p);
  check(MPI_Gather(&mine, 1, MPI_LONG_LONG, counts.data(), 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD),
        "MPI_Gather");
  std::vector<int> c(p), d(p);
  long long total = 0;
  if (rank() == 0) {
    for (int q = 0; q < p; ++q) {
      if (total > std::numeric_limits<int>::max() - counts[q]) {
        throw std::runtime_error("gather: more than 2 GB");
      }
      c[q] = static_cast<int>(counts[q]);
      d[q] = static_cast<int>(total);
      total += counts[q];
    }
  }
  std::vector<unsigned char> all(static_cast<std::size_t>(total));
  check(MPI_Gatherv(data, static_cast<int>(bytes), MPI_BYTE, all.data(), c.data(), d.data(),
                    MPI_BYTE, 0, MPI_COMM_WORLD),
        "MPI_Gatherv");
  return all;
}

void broadcast(unsigned char* data, std::size_t bytes, int root) {
  check(MPI_Bcast(data, static_cast<int>(bytes), MPI_BYTE, root, MPI_COMM_WORLD), "MPI_Bcast");
}

}  // namespace detail

#else  // one rank, no MPI

Session::Session(int*, char***) {}
Session::~Session() = default;
void after_error() {}
int rank() { return 0; }
int size() { return 1; }
void global_reduce(double*, int, ReduceOp) {}
long global_sum(long local) { return local; }
long global_max(long local) { return local; }
bool global_any(bool local) { return local; }

std::optional<std::string> first_failure(std::int64_t key, const std::string& message) {
  if (key == kNoFailure) return std::nullopt;
  return message;
}

std::string broadcast(const std::string& value, int) { return value; }

Halo make_halo(const std::vector<int>&, const std::vector<int>&, const std::vector<HaloKey>&,
               const std::function<int(const HaloKey&)>&) {
  return {};
}

namespace detail {
void exchange(const Halo&, unsigned char*, std::size_t) {}
void exchange_reverse_or(const Halo&, unsigned char*) {}
std::vector<unsigned char> all_gather(const unsigned char* data, std::size_t bytes) {
  return {data, data + bytes};
}
std::vector<unsigned char> gather(const unsigned char* data, std::size_t bytes) {
  return {data, data + bytes};
}
void broadcast(unsigned char*, std::size_t, int) {}
}  // namespace detail

#endif

double global_reduce(double local, ReduceOp op) {
  global_reduce(&local, 1, op);
  return local;
}

void collectively(const std::function<void()>& f) {
  if (size() == 1) {
    f();
    return;
  }
  std::string message;
  bool failed = false;
  try {
    f();
  } catch (const std::exception& e) {
    failed = true;
    message = e.what();
  }
  const std::optional<std::string> first =
      first_failure(failed ? rank() : kNoFailure, message);
  if (first) throw std::runtime_error(*first);
}

}  // namespace hydro::sync
