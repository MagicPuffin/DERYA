// The unit tests' main: Catch2's session inside a sync::Session, so that the
// forest (p4est on MPI_COMM_WORLD) runs in the MPI build too, on one rank.
#include <catch2/catch_session.hpp>

#include "sync.hpp"

int main(int argc, char** argv) {
  hydro::sync::Session mpi(&argc, &argv);
  return Catch::Session().run(argc, argv);
}
