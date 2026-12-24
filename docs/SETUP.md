# Setup

Verified working sequence (Ubuntu 24.04, GCC 13.3.0, CMake 3.28.3, Python 3.12).

## C++ toolchain

```
apt-get install cmake   # 3.20+ required; project uses FetchContent
cmake --preset default        # or: cmake -S . -B build (same default build type)
cmake --build --preset default
ctest --preset default
```

First configure fetches Catch2 (v3.7.1), nlohmann::json (v3.11.3), libsc
(v2.8.8) and p4est (v2.8.8) from GitHub via `FetchContent` — needs network
access to `github.com`. libsc and p4est are C, so a C compiler is needed
too. libsc links the system's zlib when `find_package(ZLIB)` finds it
(`zlib1g-dev` here), else builds its own. MPI is off (`ENABLE_MPI=OFF`,
the default) and needs no MPI installation. Their sources and builds take
about 80 MB under `build/_deps/`.

## MPI build (v0.4, Task 40)

```
apt-get install libopenmpi-dev   # OpenMPI 4.1.6 here; openmpi-bin alone has no mpi.h
cmake --preset mpi               # build-mpi/, ENABLE_MPI=ON
cmake --build --preset mpi
ctest --preset mpi
mpiexec -np 2 build-mpi/src/app/hydro_run decks/sod.json /tmp/sod_dump.json
```

The one system package beyond the compiler and CMake (`decisions.md`,
"Parallelism"); the default build never needs it. libsc and p4est are
built again under `build-mpi/_deps/` with MPI, which the `mpi` preset's
`ENABLE_MPI` switches on for both. Forest decks only: the structured mesh,
and probes, run on one rank. The MPI build runs on one rank too, the same
dumps as the default build. ctest adds the `[mpi]` unit tests under
`mpiexec` on 2, 3 and 4 ranks, and the Tier 3 tests (`[ranks]`) launch
`hydro_run` on 1, 2 and 4.

- **OpenMPI counts cores, not hyperthreads, as slots**: on this 2-core
  machine `mpiexec -np 4` refuses to start without `--oversubscribe`. The
  tests pass it (the cache variable `HYDRO_MPIEXEC_FLAGS`), and so does
  `benchmark.py --ranks`.
- **An MPI program started by another one (the unit tests, which hold a
  `sync::Session`, run `hydro_run` and `mpiexec`) inherits its Open MPI
  environment.** A nested `hydro_run` still runs as its own one-rank job,
  but a nested `mpiexec` exits at once with status 1 and no message: the
  Tier 3 tests unset the `OMPI_*`, `PMIX_*`, `ORTE_*` and `OPAL_*`
  variables first.
- **libopenmpi-dev can be gone while openmpi-bin stays** (here it had been
  removed with its configuration kept, `rc` in `dpkg -l`): `mpicc` and
  `mpiexec` exist, but CMake's `find_package(MPI)` fails for lack of
  `mpi.h`. Reinstall the -dev package.

## Python tooling (oracle data generation)

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python3 scripts/gen_oracle_data.py           # all cases; or name some, e.g. noh
```

## Gotchas hit during bootstrap (Task 0), recorded so they aren't rediscovered

- **`pip install exactpack` fails — it's not on PyPI under that name.** Install
  from GitHub instead: `pip install git+https://github.com/lanl/ExactPack.git`.
  `requirements.txt` already does this.
- **The Sod solver class is not called `Sod`.** It's
  `exactpack.solvers.riemann.ep_riemann.IGEOS_Solver` — a general ideal-gas
  Riemann solver whose *default parameters* happen to be the Sod shocktube
  (`xd0=0.5`, ρ_l=1/p_l=1 vs ρ_r=0.125/p_r=0.1, γ=1.4 both sides). Verified
  against the known analytic Sod profile at t=0.2.
- **`target_link_libraries` must list `nlohmann_json::nlohmann_json`
  explicitly** — linking only `Catch2::Catch2WithMain` builds but fails at the
  `#include <nlohmann/json.hpp>` compile step in any file that needs it.
- **`requirements.txt` needs `matplotlib` explicitly, even though nothing here
  plots anything.** `exactpack/solvers/riemann/ep_riemann.py` does
  `import matplotlib.pyplot as plt` at module load time, so importing
  `IGEOS_Solver` fails with `ModuleNotFoundError: No module named
  'matplotlib'` on a clean venv that doesn't happen to have it already
  installed. This didn't surface during the original bootstrap because the
  sandbox environment used to verify Task 0 had matplotlib preinstalled for
  unrelated reasons — a real gap in that verification, not just a missing
  requirements line. `requirements.txt` now lists it explicitly.
- **Regenerated oracle data is not bit-for-bit identical across machines.**
  Running `scripts/gen_oracle_data.py` on Luca's machine (numpy 2.5.3,
  scipy-openblas 0.3.34, ExactPack 1.7.11) changes 6 of the 804 values in
  `sod.json` by 1 ulp (max relative difference 2.1e-16) compared with the
  committed file from the bootstrap environment. Repeat runs on the same
  machine are identical. The cause is floating-point rounding differences
  between library builds; `requirements.txt` doesn't pin versions. Don't
  commit a regenerated oracle file whose only changes are at this level: the
  committed file is the reference, and regression tests compare against it
  with a tolerance, never exact equality. To add a case without touching the others, name
  it: `python3 scripts/gen_oracle_data.py noh`.
