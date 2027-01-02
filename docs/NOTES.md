# Dev log

## Task 0 — repo & toolchain bootstrap

- Repo skeleton created per the agreed module layout (`src/eos`, `src/mesh`,
  `src/bc`, `src/timestep`, `src/hydro`, `src/sync`, `src/fields`, `src/io`,
  `src/app`) — directories exist, modules themselves are empty until Task 1+.
- CMake project configures and builds cleanly with Catch2 (v3.7.1) and
  nlohmann::json (v3.11.3) via `FetchContent`. Toolchain smoke test
  (`tests/unit/test_toolchain_smoke.cpp`) passes both cases via CTest.
- Deliberately no p4est/libsc dependency yet — v0.1-v0.3 use a minimal
  non-p4est structured mesh per the v0.1 backlog; p4est enters at v0.4
  (in the build since Task 33).
- Python oracle pipeline verified: ExactPack installs from GitHub (not on
  PyPI), `IGEOS_Solver` (Sod-by-default) generates a correct Sod profile at
  t=0.2, `scripts/gen_oracle_data.py` writes `tests/oracle_data/sod.json`.
- See `docs/SETUP.md` for the exact verified command sequence and the three
  gotchas hit along the way (ExactPack install source, solver class name,
  missing json link target).
- Next: Task 1 (EOS module) per the v0.1 backlog.

## Task 18 — cost scaling check (2026-11-24)

Question: Task 14 saw Taylor-Green at order 2 cost 8.3x from 40x40 to 80x80
but 24x from 80x80 to 160x160 (78 min). Is any part of the step superlinear?
**No.** The 24x was the shared machine. Measured again on the i7-7500U
(2 cores, 4 MB L3), optimized build (RelWithDebInfo), with a desktop
(Chrome) running alongside, so expect ~10% noise.

Full runs, `decks/taylor_green.json` (order 2, unlimited, t = 0.5):

| Mesh | Steps | Wall time | Per step | Per cell-step |
|---|---|---|---|---|
| 40x40 | 280 | 19.0 s | 68 ms | 42 us |
| 80x80 | 562 | 169 s | 300 ms | 47 us |
| 160x160 | 1124 | 1094 s (18 min) | 973 ms | 38 us |

So 80 -> 160 cost 6.5x, under the 8x of 4x the cells and 2x the steps. The
160x160 errors are Task 14's (E_L1 5.98e-4, E_L2 7.23e-4), so it is the same
run. 320x320 would take ~2250 steps x ~4.5 s, about 3 h; not run.

The steps double per refinement, as they should. CFL binds throughout, at
the corner cells: the domain corners are stagnation points of strain rate
pi, so the corner cells are squeezed by exp(-pi t), and the shortest cell
length is 0.208 h at t = 0.5 on every mesh (exp(-pi/2) = 0.208). That is why
dt falls ~5x over the run, at every resolution.

One step's parts, at t = 0, best of 3, in ms (scratchpad benchmark: a copy
of `src/hydro/*.cpp` with a Newton iteration counter, linked against the
build's mesh/bc/timestep):

| Part | 40x40 | 80x80 | 160x160 | 320x320 |
|---|---|---|---|---|
| geometry (`cell_face_vectors`) | 0.59 | 2.6 | 12.4 | 84 |
| thermo (`cell_thermo`) | 0.17 | 0.90 | 3.8 | 11 |
| `wall_constraints` | 0.78 | 4.2 | 11.8 | 64 |
| first-order nodal solve | 12.4 | 61 | 250 | 1036 |
| Z + nodal pressures | 0.7 | 3.0 | 10.6 | 72 |
| gradients | 0.54 | 2.5 | 9.9 | 49 |
| SP-V limiters (P + V) | 2.1 | 8.7 | 54 | 229 |
| reconstruction | 0.12 | 0.59 | 2.9 | 24 |
| second-order nodal solve | 12.3 | 37 | 180 | 793 |
| Z + corner forces | 0.53 | 3.8 | 11.3 | 48 |
| `stable_dt` | 0.92 | 4.9 | 18.5 | 79 |
| **step, order 1** | 15.2 | 70 | 301 | 1332 |
| **step, order 2 unlimited** | 58.6 | 243 | 1010 | 4425 |
| **step, order 2 SP-V** | 69.6 | 252 | 1099 | 5105 |

- Per 4x cells the order-2 step costs 4.15x, 4.15x, 4.4x; order 1 4.6x,
  4.3x, 4.4x. The 320x320 excess is in the memory-bound parts (geometry
  6.8x, reconstruction 8x): its per-cell arrays (CellFaceVectors alone are
  576 B/cell, 59 MB) are far beyond L3. Not a superlinear algorithm.
- Newton: 4 residual evaluations per solve (3 for the second-order solve at
  t = 0 from 80x80 up) at every resolution, and 3.96-4.00 per solve over the
  whole 80x80 run. Iteration counts do not grow with refinement or in time.
- The nodal solves are ~85% of an order-2 step (4 solves per step, two per
  stage). Each Newton evaluation makes four passes over the corners
  (impedances, assembly, flux scale, Jacobian impedances and assembly). That
  is where an optimization would go. It is not needed for scaling and was
  not done (Task 18 is not an optimization pass).

Cost model for the v0.3 resolutions (Task 16, provisional): ~40 us per
cell-step at order 2, ~13 us at order 1, on this machine, alone. A run's
cost is cells x steps x that; the step counts depend on each problem's
dt history.

No follow-up fix task: nothing is superlinear.

## Task 19b — why LeBlanc's shock is ahead (2026-11-25)

Task 19 found the shock 0.34-0.41 ahead of the exact 7.975 at 900 uniform
cells, and no closer at 1800. **Not a defect.** Method: an independent 1D
model of the order-1 step in numpy (`scripts/leblanc_1d.py`, ~2.5 min),
the same two-shock nodal solve, forward Euler and dt controller. It
reproduces hydro_run's shock to 2e-4 at 225, 450 and 900 cells and runs
the meshes hydro_run cannot afford. Full table and reasoning in
`vv_catalog.md`, "Why the shock is ahead".

- Uniform meshes converge, slowly: +0.42 (1800), +0.32, +0.21, +0.13
  (14400).
- Refining the light gas alone: no change. Refining the heavy gas alone,
  or only its last 0.05 before the contact ([2.95, 3], the mass that
  becomes the heavy plateau): fixed, +0.035 at x64, +0.007 at x256.
- Cause: start-up entropy. The first heavy cell expands into a near-vacuum
  against a face pressure far below its own, so it ends with 5.3x the
  isentropic P / rho^gamma (next cells 2.4x, 1.6x). At 900 cells those
  cells are the whole plateau and hold the contact at 6.2e-4 instead of
  p* = 5.16e-4.
- The exact Riemann solver (Lagrangian Godunov) is worse (+0.84 at 450)
  and converges the same way (+0.15 at 14400), so the two-shock
  approximation is not the cause; CFL 0.1 moves the shock
  by 0.01.
- Literature: shock-speed errors from the contact's start-up error on
  LeBlanc are known for Eulerian schemes too (Ramani, Reisner, Shkoller,
  arXiv:1806.08023, Sec. 5.4; ~2000 cells usually used).

Open: the gate's LeBlanc bound cannot be met on the uniform 900-cell mesh;
change the setup (a refined layer at the contact, needs a graded-mesh deck
key) or the bound. Luca's decision (`backlog.md` Task 19b).

## Task 26 — benchmark baseline and the step's profile (2026-12-14)

Gate agreed with Luca (`roadmap.md`, "v0.3.5 and parallelism"): every
benchmark dump bit-identical to the reference written here, at 1, 2 and 4
threads and without OpenMP; Sedov 120 at order 2 within ~15 min of wall
time at the best thread count.

**Benchmark** (`scripts/benchmark.py`; reference
`tests/reference_dumps/hashes.json`, from the build at 5f52304,
RelWithDebInfo, i7-7500U, alone but for a desktop). Best of 3, serial;
every deck gave the same hashes in all 3 repeats. A gprof build gives the
same Sedov hash, so the instrumentation changes nothing either.

| Deck | Cells | Steps | Wall s | Per cell-step | Peak RSS MB |
|---|---|---|---|---|---|
| sod_200_o1 | 800 | 426 | 3.20 | 9.4 us | 18.8 |
| sod_200_o2 | 800 | 427 | 14.13 | 41 us | 18.8 |
| noh_200_o1 | 200 | 1532 | 4.54 | 15 us | 18.8 |
| noh_200_o2 | 200 | 1836 | 19.57 | 53 us | 18.8 |
| sedov_60_o2 | 3600 | 1616 | 332.2 | 57 us | 21.9 |
| kidder_20_o2 | 1600 | 456 | 29.13 | 40 us | 22.0 |
| guderley_50_o2 (t = 0.6) | 1500 | 284 | 24.00 | 56 us | 22.0 |
| taylor_green_80_o2 | 6400 | 562 | 137.7 | 38 us | 24.9 |

~9.4 min per repeat. Noise: the same build, one repeat, ran 6% slower
(speedup 0.94 on Sod and Guderley), so a speedup under ~1.05 is not a
measurement; use the default 3 repeats. The peak RSS is the executable's ~18 MB floor plus
a few MB: these meshes are too small to measure memory per cell (Task 18's
~3.4 KB/cell was at 160x160 and up), so Task 28 needs a larger deck for
that (e.g. Taylor-Green 160, ~18 min) on top of this set.

**Profile** (gprof, `-pg` on the RelWithDebInfo flags, in a scratchpad
build; `perf` is blocked here, `perf_event_paranoid` = 4). Shares of the
run, inclusive of callees where marked. gprof's per-call counter inflates
functions called hundreds of millions of times (`solve_nodal_velocity`,
`tangential`), so their shares are upper bounds.

| Part | Sedov 60 o2 | Kidder 20 o2 | Sod 200 o1 |
|---|---|---|---|
| **nodal solves (inclusive)** | **87.6%** | **84.8%** | **79.1%** |
| of which `assemble_nodal_system` (residual and Jacobian) | 42.3 | 39.3 | 35.9 |
| `solve_nodal_velocity` (per node, per Newton step) | 17.7 | 15.6 | 12.8 |
| `scaled_impedances` (in the solves) | 13.9 | 12.4 | 13.5 |
| `nodal_velocities` itself (guess, residual, update loops) | 9.8 | 8.9 | 9.5 |
| `wall_constraints` (inclusive) | 2.7 | 3.9 | 4.8 |
| `cell_face_vectors` (inclusive) | 2.0 | 3.4 | 8.9 |
| SP-V limiters (inclusive; of which `node_neighborhoods`) | 2.9 (1.8) | 3.8 (2.3) | - |
| gradients | 1.7 | 2.0 | - |
| everything else (thermo, corner forces, updates, dt, I/O) | 5.8 | 6.0 | 12.0 |

Since Tasks 22b-23d the step's shape is Task 18's: the nodal solves are
~85%, and the SP-V boundary controls cost nothing visible
(`apply_pressure_bcs` 0.3% on Sedov, 0.5% on Kidder).

- **Newton:** 4 residual evaluations and 3 Jacobians per solve on Kidder
  and Sod (Task 18's 4 on Taylor-Green), but **6 and 5 on Sedov** (38779
  residual evaluations, 32315 Jacobian steps, 6464 solves). That is why
  Sedov costs 57 us per cell-step where the others cost ~40, and Sedov 120
  is the gate's target. A better initial guess (the previous solve's V,
  e.g. the predictor's for the corrector) would cut iterations but changes
  the converged V at round-off, so the dumps: not bit-identical, out of
  v0.3.5 unless Luca says otherwise.
- **Per Newton evaluation, recomputed though fixed within a solve:** each
  `assemble_nodal_system` takes |Sn| (a sqrt) and Sn x Sn / S per corner
  face (fixed per solve, as are the corner pressures and velocities);
  `solve_nodal_velocity` completes each node's walls to a tangent basis
  (fixed per step) on every Newton step; `wall_constraints` runs once per
  solve (4 per step at order 2) and recomputes the boundary faces' area
  vectors. `node_neighborhoods` (the limiters' stencils, fixed topology
  and per-step positions) is built twice per stage.
- **Allocations** (an `LD_PRELOAD` malloc counter, differenced between
  two end times of each deck): Sedov 60 o2 794k mallocs and 132 MB per
  step (220 per cell, 37 KB per cell); Kidder 20 o2 255k (160 per cell);
  Taylor-Green 80 o2 629k (98 per cell); Sod 200 o1 24k (30 per cell).
  The many small ones: `solve_nodal_velocity` copies its walls into a
  vector and builds the tangent basis in another, ~2 heap allocations per
  node per Newton step (465M of the run's reallocations on Sedov);
  `node_neighborhoods` ~22k `vector<int>` growths per call;
  `wall_constraints` ~16k per call. The large ones: every `std::vector`
  per call (impedances, the nodal system, R, J) per Newton evaluation.

**Order of Tasks 27-29.** Unchanged: Task 27 (the Newton loop) first, it
is ~85% of every deck. Within it, by measured share: the assembly (fuse
the residual and Jacobian passes, keep |Sn| and Sn x Sn / S per solve),
the impedances, then `solve_nodal_velocity`'s tangent bases once per step
(allowed in `src/bc`) and `wall_constraints` once per step. Task 28 then
(the allocations above, `node_neighborhoods` once per mesh topology, and
memory per cell on a larger deck), Task 29 last. Estimate, not a promise:
if Task 27 halves the nodal solves and Task 28 takes ~10% off the rest,
Sedov 120 goes from 90.6 to ~50 min serial, ~25-30 min at 2 threads,
short of the ~15 min target unless Newton itself gets cheaper per
iteration than that.

## Task 27 — the Newton loop (2026-12-17)

Every change bit-identical (benchmark hashes, all 8 decks; ctest 124
green). Five changes measured one at a time, each against the previous
build in the same session, best of 3, interleaved (Sod 200 o2 and Kidder
20 o2; the desktop was busy, so the absolute timings drift ~10% between
sessions while the same-session ratios hold):

| Change | Sod 200 o2 | Kidder 20 o2 | Kept |
|---|---|---|---|
| A: tangent bases and boundary pressure forces once per solve | 1.21x | 1.15x | yes |
| B: one pass for Z, M, B, flux; J in a second pass when not converged; per-corner-face \|Sn\|, normal velocity, S\|P\| once per solve | 1.13x | 1.13x | yes |
| B2: B with J in the first pass (wasted on the converged evaluation) | 0.98x of B | 0.89x of B | no |
| C: wall constraints, tangent bases and pressure forces once per stage (`NodalBoundary`) | 1.12x | 1.02x | yes |
| D: M and J in the one pass as SSE2 pairs, one `divpd` for both | 1.21x | 1.18x | yes |
| E: `cell_face_vectors` computes each face once, not once per side | 1.00x | 1.00x | no |

Why D works: bit-identity keeps the 9 divisions of `Z * Sn[i] * Sn[j] / S`
per matrix per corner face (a reciprocal would round differently), ~19
per corner face per evaluation, and on this CPU `divpd` (2 lanes) costs
what `divsd` costs. GCC 13 at -O2 vectorized neither the scalar loops nor a
plain `double[2]` version (1 `divpd` and 5 `divsd` in the function), hence
the vector extension (`decisions.md`).

**Benchmark, final build against the pre-v0.3.5 build (d0cb03f), the same
session**, best of 3, serial, wall seconds:

| Deck | Before | After | Speedup |
|---|---|---|---|
| sod_200_o1 | 3.26 | 2.44 | 1.34 |
| sod_200_o2 | 15.38 | 9.25 | 1.66 |
| noh_200_o1 | 5.27 | 3.07 | 1.72 |
| noh_200_o2 | 19.87 | 12.21 | 1.63 |
| sedov_60_o2 | 331.95 | 192.92 | 1.72 |
| kidder_20_o2 | 28.89 | 19.95 | 1.45 |
| guderley_50_o2 (t = 0.6) | 23.95 | 14.21 | 1.69 |
| taylor_green_80_o2 | 131.70 | 79.80 | 1.65 |

Kidder's 1.45 is low against its interleaved runs of the same binary
(16.9-17.6 s, 1.65-1.72x): noise in that repeat set. Sod at order 1 gains
least: one solve per step, no stage to share the boundary with, and more
of its step outside the solves (Task 26: 79%). Sedov 120 at order 2,
90.6 min before v0.3.5, would be ~53 min serial at 1.72x, against the
~15 min target: Task 28 and the threads of Task 29 have ~3.5x to find.


## Task 28 — memory per cell (2026-12-19)

Every change bit-identical (benchmark hashes, all 8 decks, 3 repeats each,
deterministic; ctest 124 green).

**How measured.** The benchmark's meshes sit on the executable's ~18 MB
floor, so memory per cell is the difference between two meshes, 160x160 and
320x320, run a few steps (Sedov at order 2 with SP-V, 8 and 30 steps;
Taylor-Green unlimited, 1 and 2): peak RSS (`ru_maxrss`), and the peak of
the live heap from an `LD_PRELOAD` shim that sums `malloc_usable_size` over
`malloc`/`calloc`/`realloc`/`free` (scratchpad, not in the repo). Task 18's
~3.4 KB/cell is this live peak (3357 B on Sedov, 3381 on Taylor-Green).

**The finding: RSS grew with every step on large meshes.** On the Task 27
build, Sedov at 320x320 had 800 MB of RSS after 3 steps, 1422 after 8, 2517
after 16 and 4197 after 30, for a live heap of 328 MB (44 KB/cell of RSS
against 3.4 of data); at 160x160 nothing grew. `mallinfo2` at exit: a 1.2 GB
heap, all free, 20 MB of it releasable at the top. Not a leak but
fragmentation: each step made ~4.9 million small allocations
(`wall_constraints`' per-node `vector<vector<Vec3>>` and its values, every
stage; `node_neighborhoods`' per-cell `vector<vector<int>>`, twice per
stage), glibc carved them out of the freed per-stage arrays, and the next
array then fitted only at the heap's top. A full Sedov 320 run (thousands of
steps) would have run out of memory. Fixed in the code: no small allocations
per node or cell (`decisions.md`, "No heap allocation per node or per cell
in a step"). After change F below, Sedov 320 stays at 381 MB from step 30
to step 72, with ~4100 allocations in the whole 30-step run (148 million
before).

Tried and rejected, the allocator instead of the code (`mallopt` in
`main`, which also stops the growth): a fixed `M_MMAP_THRESHOLD` at glibc's
128 KiB default maps every per-stage array and faults it in, 0.87x on Sod
200 o2, 0.84x on Kidder 20 o2 and Taylor-Green 80; at 4 MiB the trim
threshold, fixed with it at 128 KiB, returns the heap's top every stage
(0.90x on Kidder); 4 MiB with the trim at 8 MiB is neutral on the benchmark
but 0.91x on Sedov 160, whose arrays are mapped.

**Changes**, one at a time; memory per cell (live heap / RSS, the 160-320
difference) and wall time against the previous build, interleaved, best of
3, Sod 200 o2 and Kidder 20 o2:

| Change | Sedov heap | Sedov RSS | TG heap | TG RSS | Sod | Kidder |
|---|---|---|---|---|---|---|
| Task 27 build | 3357 | 44220 (growing) | 3381 | 3555 | | |
| B: predictor in place, a copy of the moving fields only, not of the state with its mesh; E: `node_neighborhoods` flat (`NodeNeighborhoods`), built once by the driver | 3246 | 4651 (still growing, ~17 MB/step) | 3205 | 3288 | 1.12x | 1.13x |
| F: wall normals in fixed arrays (`bc::WallNormals`) | 3310 | 4013 (flat) | 3269 | 3156 | 1.09x | 1.02x |
| C: the gradient stage's arrays (V1, P1, gradients, limiters) freed before the second solve; D: no S\|P\| per corner face in the solve (computed in the loop; 192 B/cell alone, 0.98x and 1.00x alone) | 2766 | 3164 | 2724 | 2510 | 0.93x | 0.98x |
| G: one basis per node for the walls and their tangent space (`bc::WallBasis`, was the walls plus a `TangentBasis`) | 2605 | 2598 | 2564 | 2157 | 1.08x | 1.02x |

So -22% of live memory per cell (3357 to 2605 B on Sedov) and, on large
meshes, RSS equal to it instead of growing without bound. On Sedov 320, 30
steps, Task 27 build against the final one, interleaved, 2 runs each:
118.4 to 106.8 s (1.11x, the benchmark's gain), 4197 to 267 MB of RSS,
the same dump. C+D's 0.93x on Sod is most likely noise: C does no
arithmetic, D alone measured 0.98x and 1.00x, and the next build (G) gained
it back against C+D; the noise between sessions is ~5% (Task 26). Not done: sharing `stable_dt`'s
face vectors with the next predictor (Task 27's leftover, ~2% of a step,
below the benchmark's resolution), which would keep a 576 B/cell array
alive across the driver and `timestep`; and `StageFluxes::forces` as
per-cell sums (192 to 32 B/cell, bit-identical, but tests read the corner
forces).

Where the remaining ~2.6 KB/cell goes, estimated from the array sizes at
the peak (the second solve of the corrector stage, a 2D slab having ~2
nodes per cell; the sum matches the measured peak): face vectors 576
B, the solve's per-corner-face S and normal velocity 384 and per-node
arrays ~450 (M and J pairs 288), corner values 256, the state 256, the
predictor stage's results 248, wall bases and velocities 208, the
predictor's saved fields 80, the rest under 50 each.

**Benchmark, final build** (`benchmark.py`, best of 3, serial, wall s,
against Task 26's reference; every dump identical in all 3 repeats):

| Deck | Wall s | Speedup vs reference | Task 27 vs final, interleaved |
|---|---|---|---|
| sod_200_o1 | 2.18 | 1.47 | 1.04 |
| sod_200_o2 | 7.85 | 1.80 | 1.19 |
| noh_200_o1 | 2.73 | 1.66 | 1.12 |
| noh_200_o2 | 10.85 | 1.80 | 1.17 |
| sedov_60_o2 | 171.88 | 1.93 | 1.12 |
| kidder_20_o2 | 15.98 | 1.82 | 1.15 |
| guderley_50_o2 (t = 0.6) | 12.58 | 1.91 | 1.12 |
| taylor_green_80_o2 | 78.62 | 1.75 | 1.05 |

The order-2 SP-V decks gain most (no stencils rebuilt, fewer allocations);
Taylor-Green (unlimited) and Sod at order 1 least. Sedov 120 at order 2,
90.6 min before v0.3.5, would be ~47 min serial at 1.93x, against the ~15
min target: Task 29's threads give at most ~2x on this machine, so ~1.6x is
still missing.

## Task 29 — OpenMP threads (2026-12-20)

Every dump bit-identical to Task 26's reference: the whole benchmark, 3
repeats each, deterministic, from the build without OpenMP
(`build-serial`, `-DHYDRO_OPENMP=OFF`) and from the OpenMP build at 1, 2
and 4 threads (also in runs under outside load, below). ctest green (126)
in both builds. No loop needed bisecting.

**What changed** (`decisions.md`, "OpenMP threads keep the serial
arithmetic"): the cell and node loops of the step in
`#pragma omp parallel for schedule(static)`; the node sums of the nodal
solve (the Newton assembly, the initial guess) as gathers over
`mesh::node_corners` in the serial order; min/max reductions only;
`cell_thermo`'s errors thrown after its loop, for the lowest failing cell;
the SP-V limiters without a vector of controls per cell. The topology
(`StepTopology`: node corners and SP-V stencils) built once by the driver.

**Step 1, the gathers serially** (no pragmas; wall s, best of 3, against
the Task 28 build run in the same session): 0.82x on Sod and Noh (both
orders), 1.00x on Sedov, Kidder and Guderley, 0.98x on Taylor-Green. The
thin meshes lose: their nodes are numbered by z layers, so in node order a
gather over a 200x2x2 mesh passes over the whole strip four times, out of
L2. Visiting the nodes in the order a loop over the cells first reaches
them (`NodeCorners::order`; no sum changes) brings Sod and Noh to
0.86-0.93x. The rest of the cost is the gather itself (a variable number
of terms per node instead of the scatter's fixed 6x4 loops).

**Step 3, wall time** (s, best of 3, on a quiet machine; the speedup
columns against the serial build and against the Task 28 build of this
session):

| Deck | Task 28 | serial build | 1 thread | 2 threads | 4 threads | best vs serial | best vs Task 28 | vs reference |
|---|---|---|---|---|---|---|---|---|
| sod_200_o1 | 2.18 | 2.44 | 2.37 | 1.37 | 1.55 | 1.78 | 1.59 | 2.34 |
| sod_200_o2 | 7.50 | 8.68 | 8.24 | 4.63 | 5.18 | 1.87 | 1.62 | 3.05 |
| noh_200_o1 | 2.65 | 2.90 | 2.88 | 1.69 | 1.98 | 1.72 | 1.57 | 2.69 |
| noh_200_o2 | 10.48 | 11.23 | 11.74 | 6.38 | 7.32 | 1.76 | 1.64 | 3.07 |
| sedov_60_o2 | 168.71 | 172.43 | 175.92 | 97.97 | 100.07 | 1.76 | 1.72 | 3.39 |
| kidder_20_o2 | 15.91 | 16.39 | 16.55 | 9.95 | 9.72 | 1.69 | 1.64 | 3.00 |
| guderley_50_o2 (t = 0.6) | 12.47 | 12.89 | 13.00 | 7.98 | 7.65 | 1.69 | 1.63 | 3.14 |
| taylor_green_80_o2 | 78.09 | 79.81 | 80.73 | 48.49 | 46.26 | 1.73 | 1.69 | 2.98 |

Two threads give 1.6-1.9x over the serial build on the machine's 2
cores; the hyperthreads add nothing (within 5% of 2 threads on the 2D
decks, 11-17% slower on the small Sod and Noh ones, where a step is short
and the barriers count). Net of the gathers' serial cost, 1.57-1.72x over
Task 28 and 2.3-3.4x over the reference.

**Outside load.** A first pass at 2 and 4 threads ran while a browser
played a video (about half a core): 4 threads became 2-3x slower than 2
on most decks (Taylor-Green 127 s, Sod 200 o2 13.9 s, CPU time 3x the
wall time), and even 2 threads lost 10-40%. libgomp's threads spin
while waiting for each other, and one descheduled thread holds up every
barrier; dozens of parallel regions per Newton solve make that frequent.
`OMP_WAIT_POLICY=passive` degraded far less under the same load (Sod 200
o2 at 4 threads 8.0 s instead of 13.8). The same effect slowed ctest from
70 s to over 10 min (4 jobs x 4 threads): ctest now runs at one thread.
The table above is from the re-run with the browser paused.

**Memory.** Sedov 320 (order 2, SP-V) at 2 and 4 threads: 287 MB of peak
RSS after both 30 and 72 steps (flat: no arena growth from the threads),
against Task 28's 267 MB serially; the node corners take 128 B/cell
(~13 MB here), the rest is thread stacks and the runtime.

**Sedov 120 at order 2**, estimated from Sedov 60: Task 28 estimated ~47
min serially; at 2 threads ~47 x 97.97 / 168.71 = **~27 min** (from 90.6
min before v0.3.5, 3.3x), against the ~15 min target: ~1.8x short. The
threads gave what 2 cores can (1.76x on Sedov); the rest would have to be
serial work.


## Task 30 — v0.3.5 acceptance (2026-12-20)

On the final build (ab84009, RelWithDebInfo, i7-7500U, the machine idle
but for a desktop; load ~2 during the 2-thread runs).

**The report, fresh.** `make_report.py --expensive --fresh --jobs 4` with
one OpenMP thread per job: 1 h 16 min of wall time, 4.3 h of CPU (~2.5 h
of wall before v0.3.5, Task 25). Every one of its 146 files in
`build/report/dumps` (decks, final and intermediate dumps) has the SHA-256
of the 2026-12-14 report's, from the build before v0.3.5; so the tables
are the same, character for character, and the 11 figures are the same
bytes. Gates PASS. Run as documented before this task, the 4 jobs would
each have started 4 threads (16 spinning threads on 4 hardware threads,
Task 29's slowdown): the script now sets `OMP_NUM_THREADS=1` unless the
caller set it.

**Sedov 120 at order 2**, alone (5233 steps, 48 MB peak RSS, the
report's dump at both thread counts): **24 min 45 s** of wall time at 2
threads (2596 s of CPU), **19 min 32 s at 4** (4538 s of CPU). From 90.6
min before v0.3.5 that is 3.7x and **4.6x**; the ~15 min target is 1.30x
away at the best, 4 threads. Task 29's estimate (~27 min at 2) assumed the
hyperthreads add nothing, as on Sedov 60 there; on this 4x larger mesh
they add 1.27x (more work between barriers). Why the rest is out of reach
without changing results: the threads give what 2 cores and their
hyperthreads give, and the serial work of Tasks 27-28 gave 1.93x on
Sedov; what remains of a step is still the nodal
solve's Newton loop (6 residual evaluations per solve on Sedov, against 4
on the other decks, Task 26), whose arithmetic the bit-identity rule
keeps operation for operation (`decisions.md`, "Speedups keep every
floating-point operation"). The next factor would come from fewer Newton
iterations (a better initial guess: the previous solve's V), which
changes the converged V at round-off, hence the dumps: a decision for
Luca, not a v0.3.5 speedup.

**Guderley 100 to t = 0.9**, alone, 2 threads (the report's dumps, all
16): order 1 5 min 50 s (14061 steps), order 2 23 min 30 s (15044 steps),
against 22 and 118 min of CPU in Task 24 (4 jobs on the 4 hardware
threads, so those include the hyperthreads' slowdown). The cost after the
collapse grows ~16x per doubling (4x the cells, ~4x the steps: dt is set
by the axis prisms, `vv_catalog.md`, "Guderley"; 50 to 100 at order 2 was
16.2x in Task 24), so **Guderley 200 to t = 0.9 would take ~1.6 h (order
1) and ~6.3 h (order 2) of wall time at 2 threads**, ~8 h run one after
the other, overnight (4 threads would likely take ~20% less, as on Sedov
120; not measured); ~6 h and ~31 h of CPU before v0.3.5. Affordable
now, but skipped for now (Luca, 2026-12-20): the family stays 50 and
100 to t = 0.9, 200 to t = 0.6.

**The benchmark** at the gate's thread counts, one repeat each (Task 29
ran 3): every dump identical to the reference, all 8 decks, from the build
without OpenMP and at 1, 2 and 4 threads. Wall s (speedup against the
reference):

| Deck | serial build | 1 thread | 2 threads | 4 threads |
|---|---|---|---|---|
| sod_200_o1 | 2.20 (1.45) | 2.18 (1.47) | 1.38 (2.32) | 1.37 (2.33) |
| sod_200_o2 | 8.43 (1.68) | 7.78 (1.82) | 4.74 (2.98) | 4.49 (3.15) |
| noh_200_o1 | 2.96 (1.53) | 2.84 (1.60) | 1.75 (2.60) | 1.75 (2.60) |
| noh_200_o2 | 11.48 (1.70) | 11.02 (1.78) | 6.62 (2.96) | 6.21 (3.15) |
| sedov_60_o2 | 167.60 (1.98) | 163.13 (2.04) | 97.49 (3.41) | 88.58 (3.75) |
| kidder_20_o2 | 15.42 (1.89) | 15.41 (1.89) | 9.32 (3.13) | 8.38 (3.48) |
| guderley_50_o2 (t = 0.6) | 12.15 (1.97) | 12.16 (1.97) | 7.41 (3.24) | 6.60 (3.64) |
| taylor_green_80_o2 | 74.75 (1.84) | 74.71 (1.84) | 45.28 (3.04) | 40.42 (3.41) |

Unlike Task 29's table, 4 threads beat 2 here by 0-12% (8-12% on the 2D
decks); one repeat, so within the ~5% noise for the small decks, but the
same direction as Sedov 120 above. On a quiet machine 4 threads are the
best count; under outside load, 2 (Task 29).

## Task 32 — polyhedral `Mesh` (CSR) (2026-12-20)

`mesh::Mesh` is CSR (corners g, cell faces j, face corners e, face nodes;
`mesh.hpp`), and the hex constants are gone from hydro, limiter,
gradients, timestep, bc, io and the driver. Only the structured generator
still knows hexes (a private face table in `mesh.cpp`).

**Bit-identity.** `benchmark.py`, all 8 decks, 3 rounds, each round the
build without OpenMP (`build-serial`) and the OpenMP build at 1, 2 and 4
threads: **all 96 dumps identical to Task 26's reference**, and so were
the 48 baseline runs below. ctest green (128).

**The corner order (a change from Task 31's plan).** With the generator's
corners in p4est order (2 and 3, 6 and 7 swapped), Sod 200's dumps differ
at both orders. The cell volume, `update_cells`, the node average x_c and
the dumps' centroids, and `stable_dt`'s dV/dt each sum over a cell's
corners in storage order. So the hand-rolled mesh keeps its own order, and
p4est's order is the forest's (`decisions.md`, "Mesh layout").

**Speed** (wall s, best of 3). The machine was not quiet: ~1 core of
outside load (desktop processes, load 1-2 before each threaded run). So
the baseline is the commit before this task (96add52), built in a scratch
tree and run interleaved with the new build, round by round.

| Deck | serial build | 1 thread | 96add52, 1 t | 2 threads | 96add52, 2 t | 4 threads | 1 t vs base | 2 t vs base |
|---|---|---|---|---|---|---|---|---|
| sod_200_o1 | 2.47 | 2.49 | 2.47 | 1.62 | 1.58 | 1.55 | 1.01 | 1.03 |
| sod_200_o2 | 8.13 | 8.19 | 8.77 | 5.02 | 5.32 | 4.63 | 0.93 | 0.94 |
| noh_200_o1 | 3.23 | 3.30 | 3.19 | 2.16 | 1.97 | 2.11 | 1.03 | 1.10 |
| noh_200_o2 | 11.33 | 11.56 | 12.49 | 7.36 | 7.34 | 6.87 | 0.93 | 1.00 |
| sedov_60_o2 | 175.17 | 174.53 | 185.69 | 92.58 | 100.48 | 84.65 | 0.94 | 0.92 |
| kidder_20_o2 | 15.60 | 15.61 | 17.48 | 9.14 | 9.79 | 8.40 | 0.89 | 0.93 |
| guderley_50_o2 (t = 0.6) | 12.86 | 12.81 | 14.01 | 7.15 | 7.89 | 6.38 | 0.91 | 0.91 |
| taylor_green_80_o2 | 79.49 | 79.41 | 85.49 | 44.52 | 46.65 | 40.25 | 0.93 | 0.95 |

The decks that matter (order 2, 2D) are 5-11% faster. `cell_face_vectors`
now computes each face once (it used to compute an interior face once from
each side) and copies it out. The flat arrays also drop the per-entry
divisions of the old packed corner indices. On first-order Sod and Noh it
is about even, within the ~5% noise of Task 26. The worst is noh_200_o1 at
2 threads, 10% slower (2.16 s against 1.97). That is a 2 s run under
outside load, and the same deck at 1 thread is 3% slower; recorded, not
chased. The 4-thread column beats 2 threads here, unlike Task 29: the
outside load leaves hyperthreads idle at different times, so it is not a
comparable number.

**Memory.** Peak RSS is unchanged on the benchmark (18-25 MB, the
executable's floor). Estimated from the array sizes, per hex cell: the
mesh gains `cell_face_corners` and its offsets (~120 B), and
`NodeCorners` gains `face_corner_cells` (96 B). `cell_face_vectors`'
per-face scratch (~290 B on a 2D slab) is freed before the nodal solve,
whose arrays set the peak (Task 28). So roughly +220 B/cell on the ~2.6
KB of Task 28, not measured: the benchmark meshes are too small to show
it.

**How much the corner order changes, measured (2026-12-21).** Rebuilt once
with p4est's order and compared cell by cell with the reference dumps (max
|difference| over the field's max |value|): Sod 200 order 1 5e-14, order
2 1.5e-13, Noh 200 order 2 1.9e-13, Kidder 20 order 2 4.3e-13 (density;
pressure and velocity below 1.1e-13). The step counts are the same
(426, 427, 1836, 456). Round-off, so no discrete switch flipped, and far
inside the 1e-10 of the forest comparison. A unit test now holds the
solver to this: the same steps in both orders agree to 1e-12
(`test_hydro.cpp`, "steps do not depend on the order of a cell's
corners").

## Task 33 — p4est and libsc in the build

Both v2.8.8 through `FetchContent`, configured without a hitch: p4est saw
libsc's `SC::SC` and skipped its own submodule, zlib came from the system,
jansson, MPI and p6est off. Their sources and builds add about 80 MB to
`build/_deps/`. Their version comes from `git-version-gen` on the clone,
so the configure log reads "2.8.8". The other local trees
(`build-debug/`, `build-serial/`) fetch them on their next configure.

**Tree numbering of a brick.** `p8est_connectivity_new_brick` numbers the
trees in Morton (Z) order over (i, j, k), not lexicographically. On a
4 x 4 x 1 brick, rows j = 3 down to 0:

```
10 11 14 15
 8  9 12 13
 2  3  6  7
 0  1  4  5
```

`Forest::tree_at` finds a tree from its first vertex, whose coordinates
are its brick position (i, j, k). Task 34 will need it to place a tree's
corners at the hand-rolled generator's node (i, j, k).

**The smoke test's counts** were derived by hand before the first run
(`test_forest.cpp` comments) and all matched: refining the corner tree of
a 3 x 2 x 1 brick to level 2 and balancing with `P8EST_CONNECT_FULL`
refines exactly the three trees touching it (two by a face, one by an
edge) once, to 90 leaves.

## Task 34 — the uniform forest as the mesh (2026-12-21)

`Forest::mesh` turns an unrefined brick forest into a `Mesh`, and
`mesh.producer: "forest"` puts a deck on it; every deck in `decks/` but
Guderley's now is. The nodes are the structured generator's, bit for bit
(`mesh::structured_node_position`), in another numbering.

**Across the switch** (rule 1 of `decisions.md`, "Ordering"). Each small
deck at both orders, structured against forest, cells matched by
centroid; the largest relative density difference, and the step counts
(the same in every case):

| Deck | order 1 | order 2 | steps (o1 / o2) |
|---|---|---|---|
| Sod (100x2x2) | 8.4e-14 | 1.1e-13 | 211 / 212 |
| Noh (100) | **1.2e-9** | 8.9e-14 | 856 / 999 |
| Saltzman (100x10) | 5.1e-13 | 5.5e-13 | 1052 / 1122 |
| Kidder 10 | 1.0e-13 | 1.6e-13 | 221 / 227 |
| Taylor-Green 20 | 9.8e-15 | 1.2e-14 | 117 / 139 |
| Sedov 30 | 3.5e-14 | 2.7e-14 | 508 / 512 |
| LeBlanc layer 225 | 1.9e-12 | 1.7e-11 | 1702 / 1936 |

ctest holds these (`test_driver.cpp`, "producers: ..."), at 1e-10 except
Noh at order 1.

**Noh at order 1, traced.** The 100 x 1 x 1 brick's cells come out in the
structured order, so only round-off differs (the corner order, face
ownership). Probing cells 22-24 on both producers: below 1e-12 up to step
300, then 2.8e-10 at step 301, in gas still at rho = 1 ahead of the
shock. Probing every node: the node at x0 = 0.24 has V + 1 = 1.4-1.6e-15 on
both at step 300, then 2.5e-9 on the structured mesh and 1.1e-14 on the
forest at step 301, and the 2.5e-9 stays. A temporary print of the Newton
iteration count showed the same count on both at every step, so not that.
The cells: at step 300, cell 23 (cold, eps = E - |V|^2/2 a round-off of
0.5 - 0.5) has eps = +5.6e-17 on the structured mesh and -5.6e-17 on the
forest. `cell_thermo` clamps the negative one to zero, so the sound speed
is 7.9e-9 in one run and 0 in the other, and with it the node's impedance:
a discrete switch on the sign of one ulp. Accepted (1e-8 in ctest). The
order-2 run, and every other deck, stays within 2e-11.

**Bit-identity** (`benchmark.py`, all decks). The forest reference,
`tests/reference_dumps/forest/hashes.json`, was written once at 1 thread,
3 repeats, all identical (Chrome at ~0.3 core during it). Then, 1 repeat
each: the forest at 2 and 4 threads and from `build-serial`, all 7 decks
identical to it; the structured producer at 2 threads, all 8 decks
identical to Task 26's reference, and Sod 200 and Guderley 50 from
`build-serial` too. So the generator's refactor (node positions from
`structured_node_position`) changed nothing.

**Speed.** Forest against structured, wall s at 1 thread (the structured
numbers are Task 32's, a different session; same machine): Sod 200 o1
2.27 / 2.49, o2 7.75 / 8.19, Noh 200 o1 3.29 / 3.30, o2 12.18 / 11.56,
Sedov 60 176.2 / 174.5, Kidder 20 16.05 / 15.61, Taylor-Green 80 81.6 /
79.4. Within the ~5% noise: the numbering is no worse for the cache on
these meshes. At 2 threads in this session, Sedov 60 108.0 s on the
forest against 100.1 s structured, Taylor-Green 51.9 / 49.6, Kidder 10.85
/ 10.27 (5-8% slower, one repeat each, desktop load); not chased.

**The V&V report on the forest.** `make_report.py --expensive --fresh
--jobs 4`: every table identical to the 2026-12-20 report, digit for
digit, gates PASS. The only text that differs is three full-precision
notes, LeBlanc 900's shock (8.38344366485757 vs ...351) and Kidder 40's
order-1 entropy (0.0899248877018 vs ...0215), in the 13th-14th digit. 1 h
36 min wall, 4.8 h CPU, against 1 h 16 min in Task 30: the
Taylor-Green 160 figure runs again on the structured mesh, and the
machine had desktop load.

## Task 35 — hanging nodes (2026-12-21)

`Forest::mesh` now meshes a refined, 2:1 balanced forest: cells of
several levels, sides split against finer cells, edge-hanging nodes. The
deck key `mesh.refine` refines a forest at t = 0.

**The x_c finding (for Luca).** The linear-field test of the Green
gradient passes (`test_hanging.cpp`), as it must: the gradient does not
depend on x_c, and a reconstruction about x_c is exact when the cell value
is the field at x_c. What x_c over all nodes does change: on a cell with
hanging nodes it is not the volume centroid. The coarse cell next to a 2x
jump in a slab has 8 corners, 4 edge-hanging nodes and 1 face-hanging node
on its fine side, so x_c is 9/13 of the way across in x, 0.19 of its
length off the centroid (the corners' mean is the centroid). Seen on Sod
with the jump at x = 0.6, against the same jump with no hanging nodes
(`x_segments`, 2 x 2 cross-section throughout, the same cell lengths,
lambda_c and steps):

| Run | order 1 | order 2 |
|---|---|---|
| fine for x >= 0.6 (the deck): largest relative density difference to its twin | 2.7e-13 | 1.2e-2 (the jump's coarse cell) |
| fine for x < 0.6: the same | 3.7e-13 | 8.0e-3 (the jump's coarse cell) |
| fine for x < 0.6, order 2, x_c over the 8 corners (temporary build) | | 5.4e-13 |

So the hanging nodes are invisible to a 1D flow except through x_c at
order 2, and x_c over the corners would make them invisible there too.
The L1 error barely moves (6.62e-3 against 6.60e-3 for the deck at order
2), and the reconstruction is not conservative whatever x_c is (thesis
Eq. 2.3's remark), so nothing is wrong in conservation terms; but in that
one cell the reconstruction is first order in effect, its x_c off the
centroid by O(h). Kept as decided; the corners-only build was reverted.

**The uneven Sod (paper Sec. 6.1, Fig. 17).** Material from the jump at x
= 0.6 is at x = 0.8504 - 0.2504 / 2.125 = 0.7326 at t = 0.2. L1 (per unit
cross-section, `convergence.py`'s metric), steps, and the density of the
cells there (exact plateau 0.26557):

| Mesh | order 1 L1 | order 2 L1 | steps (o1 / o2) | at x = 0.733 |
|---|---|---|---|---|
| uniform 100 x 2 x 2 | 1.909e-2 | 6.850e-3 | 211 / 212 | |
| uniform 200 x 4 x 4 | 1.236e-2 | 3.528e-3 | 426 / 427 | |
| fine for x >= 0.6 (`decks/sod_uneven.json`) | 1.893e-2 | 6.625e-3 | 361 / 367 | up-shoot: 0.27096 (o1), 0.27150 (o2), +2.0%, +2.2% |
| fine for x < 0.6 | 1.326e-2 | 3.878e-3 | 425 / 427 | dip: 0.25738 (o1), 0.26113 (o2), -3.1%, -1.7% |

Coarse to fine gives the paper's up-shoot (its Fig. 17 shows one at x ~
0.74), fine to coarse a dip of the same origin: Noh's type #2 error, the
shock's numerical width set by the cells it crosses. The graded twins
match these to round-off at order 1, so it is the jump, not the hanging
nodes. Everything stays 1D: |v_y|, |v_z| below 1e-14 and every column's
cells equal to 6e-14. Figure: `scripts/plot_sod_uneven.py`.

**Bit-identity** (`benchmark.py`, 1 repeat, 2 threads, desktop load):
the structured producer, all 8 decks identical to Task 26's reference;
the forest, all 7 identical to the Task 34 reference. `cell_face_side`
and the lattice-point rewrite of `Forest::mesh` changed no uniform mesh.

## Task 36 — single-material remap and indirect Euler (2026-12-21)

`src/remap/` remaps a state from its mesh onto other positions of the same
nodes (paper Sec. 3.2, 3.4-3.7, one material); `ale.mode = "euler"` does it
after every step, back to the initial mesh. The choices are in
`decisions.md`, "Remap". Three things found on the way:

**The surrogate prisms cap a remap's move at h/6.** A face triangle's
prism must fit in the tetrahedron (p, p+, p*_f, x_d) of its donor, whose
volume is a third of the triangle's area times its distance to the
centroid. On a cube that is h/2, so a face can move h/6 per remap. Sod in
Euler mode moves up to ~0.2 h per step at CFL 0.25 (u = 0.93 behind the
shock, dt set by the left state's a = 1.18), so most steps split into two
remaps (406 for 214 steps at 200 x 4 x 4). Each remap adds its own
diffusion; a looser ALE CFL needs another way to place the second-order
term than the paper's surrogates.

**Ghost images at walls keep a 1D flow 1D.** The paper's Euler-AMR Sod
loses 1D-ness, which it blames on the least-squares gradients at domain
boundaries (Sec. 6.2). Ours did too, without AMR: with one-sided stencils
at the y and z walls, the second-order remap gave the cells of one x
column densities 6.5e-3 apart and |v_y| up to 4e-4 at t = 0.2. The
mechanism: a wall cell's stencil has neighbours on one side only, so a
field that curves in x gets a transverse gradient there, and the
Barth-Jespersen factor (one per quantity, from the extrapolations at all of
c's nodes) then limits the wall cells more than the interior ones. With
the mirror images across the walls in the stencil (and as limiter
controls), the columns agree to 2e-13 and |v_y|, |v_z| to 2e-15
(`test_remap.cpp` shows the transverse gradient on a 10 x 3 x 3 slab, 0.1
and more without the images, round-off with them).

**The FCR needs a round-off band.** Two ways round-off broke the 1D
symmetry again. (1) Where rho eps is uniform (the pressure plateau across
Sod's contact) a cell's corrected internal energy meets its bounds only to
round-off, so Eq. 18's coefficient was 0 or 1 by the round-off's sign; each
bound is now widened by 1e-12 of its scale. (2) A cell whose d_c is its
quadratic's root then sits exactly on that band's edge, and the check after
the face coefficients are mixed zeroed it or not by round-off: columns 3e-4
apart. The check now allows 1e-11. Neither changes a bound by more than
round-off; the tests hold the remapped cells within their bounds to 2e-11.

**Numbers** (Sod 200 x 4 x 4, order-2 hydro, t = 0.2):

| Run | L1 density | steps | remaps | wall time, 2 threads |
|---|---|---|---|---|
| Lagrange | 3.528e-3 | 427 | | 19.8 s |
| Euler, remap order 1 | 9.694e-3 | 202 | 391 | 10.9 s |
| Euler, remap order 2 | 3.710e-3 | 214 | 406 | 16.0 s |

The FCR limited 6584 face corrections over the 406 second-order remaps
(those with a non-zero correction); no cell lost its upper energy bound.

Wall times with the machine not quiet (load ~2), so only roughly: the Euler
runs take half the steps, and a second-order remap of 3200 cells costs about
as much as a quarter of an order-2 step (~16 ms against ~46 ms per step).

**Bit-identity** (`benchmark.py`, 1 repeat, 2 threads): the structured
producer, all 8 decks identical to Task 26's reference; the forest, all 7
identical to Task 34's. `decks/sod_euler.json` gives one dump from the
build without OpenMP and at 1 and 2 threads; ctest's thread test holds
Sod in Euler mode identical at 1, 2 and 4 threads. ctest 167 green.

## Task 37 — refinement and coarsening (2026-12-21)

`src/amr/` regrids a Lagrangian forest mesh (paper Secs. 5.1-5.2): the
forest adapted by flags and balanced, the old mesh preprocessed so that both
meshes tile the same volume, one swept-face remap there, the new nodes
placed by Alg. 1, and the state remapped onto the new cells. The deck's
`amr` block drives it with static regions for now. Choices in
`decisions.md`, "AMR". Found on the way:

**Item 3 is needed on more faces than the refined cell's.** The paper's
proof of volume conservation for refinement (Eqs. 21-23) needs every
non-corner node of the refined face at its edge's midpoint, hence item 3.
The same identity is behind every other face whose node set changes. A
cell that only shares an edge with a refined cell gains an edge-hanging
node on two of its faces. A cell next to a coarsened family loses one or
more. Either way the face's p*_f (the mean of its nodes) moves, and its
volume contribution, (1/3) p*_f · S with S the face's area vector,
changes by (Δp*_f · S)/3. That is zero only when the face is planar, or
when all its non-corner nodes are at midpoints. So the preprocessing
moves the edge-hanging nodes of every such face (decisions.md, "AMR").
With it, a uniform state stays uniform to 1e-13 through a mixed regrid of
a distorted three-level mesh, cell by cell, so every new cell has exactly
the volume of what it replaced.

**In Lagrange mode the edge-hanging nodes really are off their
midpoints.** Even in a 1D flow: a hanging node at the midpoint of an edge
along x moves with the flow velocity at its own position, not with the
mean of its edge's ends. On ctest's AMR Sod, 21 of the 22 regrids moved
nodes in preprocessing, each needing one remap.

**Eq. 26 has no sign.** At second order a refined cell's children take
the parent's quantities plus the limited gradient's term, and the energy
correction (the remapped kinetic energy minus |P|^2 / 2m) can be either
sign. Barth-Jespersen bounds each quantity, not the corrected internal
energy. So when a child leaves the old range over C(P(c)), the family
falls back to first order: 32 of 728 refinements on the AMR Sod.
Coarsening cannot do this (it only heats, by
Cauchy-Schwarz).

**A refine-then-coarsen round trip moves nothing.** Alg. 2 finds the
children's interior nodes exactly where Alg. 1 put them, because one
function places every lattice point from its octant's corners, summing
them in p4est order. So when nothing moves between the two regrids, the
mesh comes back bit for bit, the preprocessing remap is skipped, and the
state comes back to 1e-14.

**Numbers** (ctest's AMR Sod: decks/sod.json at order 2, walls at both
ends, [0.3, 0.8) to level 1 until t = 0.15, [0.45, 0.6) to level 2 from
0.02 to 0.1, stride 10): 22 regrids, 728 refinements and as many
coarsenings, none refused, 617 steps against 212 without AMR. The level-2
cells set dt while they exist. L1 5.39e-3 against 7.16e-3, mass and
energy to 1e-15, the flow 1D to 2e-16. CPU time on one thread (quiet machine): 52.2 s
against 2.17 s without AMR, as the cell count predicts. On the 100 x 2 x 2
base a level-1 base cell is 8 cells and a level-2 one 64, so mid-run the
mesh holds ~5600 cells against 400, for 3x the steps: ~25x the work,
leaving little for the 22 regrids.

**Bit-identity** (`benchmark.py`, 1 repeat, 2 threads): the structured
producer, all 8 decks identical to Task 26's reference; the forest, all 7
identical to Task 34's. Euler Sod (`decks/sod_euler.json`, remap order 1
and 2) dumps identical to Task 36's build: `reconstruct`'s refactor changed
no arithmetic. The AMR Sod dump is the same from the build without OpenMP
and at 1, 2 and 4 threads; ctest's thread test holds an AMR Sod identical at
1, 2 and 4 threads. ctest 179 green.

## Task 38 — AMR criteria and Lagrange-AMR (2026-12-22)

`src/amr/criteria.{hpp,cpp}`: the paper's Adiff and Ao2 (Sec. 5.3) and the
flags with the buffer, driven by the deck's `amr.criterion`. The gate's
Lagrange-AMR items pass (`vv_catalog.md`, "Lagrange-AMR against the v0.4
gate"; `scripts/amr_gate.py`). Choices in `decisions.md`, "AMR criteria"
and "AMR". Found on the way:

**Eq. 31 is printed with the wrong sign.** phi_c' + (r_c' - r_c) . grad
phi_c - phi_c is twice the difference on a linear field, while Sec. 5.3.3
says Ao2 is zero there "by definition". The unit test on a quadratic
profile (exact value sqrt(2/3) a h^2 / rho_c) caught it after the first
Sod-AMR runs, which had used the printed form and looked fine (L1 1.00x
the uniform run's, but with 967 cells against 757). Every number recorded
here is with the sign as read.

**The first steps decide the Lagrangian error.** With Eq. 27's motion
condition nothing refines at rest, so the first regrid came after 10 steps
on the base mesh, which cover t = 0.04 of Sod's 0.2 (dt from the coarse
cells). The Lagrangian cells keep the start-up error: L1 9.21e-3, 2.6x the
uniform run's, and no striding only halved it. Adapting the mesh to the
initial state at t = 0 (the open item of "v0.4 setups") brings it to
3.65e-3 (1.035x). It also puts Sedov's spike into a level-2 cell, as in
the uniform 120, which needed the spike to become a line source along z
(every refined layer takes its share).

**Three regrid defects that static regions never reached:**
- A cell refined in the same regrid as a neighbor one level finer: the
  neighbor's children put nodes at quarter points of its side, and Alg. 1's
  placement threw ("a new node off its parent's lattice"). Those nodes
  belong to the neighbor's lattice; skipped there, placed by it.
- `swept_volumes` left ~1e-33 on faces whose nodes did not move. A cell the
  regrid left alone then had to donate it, and when that cell was a
  Lagrangian dart (Sedov's center, non-star with positive volumes) the
  ALE CFL failed at every substep. Unmoved faces now sweep exactly 0. The
  Euler and static-AMR Sod dumps are unchanged by it, bit for bit.
- The guard checked every kept cell, so the same dart failed the run as "a
  kept cell is tangled". A kept cell that the regrid leaves as it was is
  no longer checked; one whose nodes the preprocessing would move is held
  off instead (flags dropped within 2 node neighborhoods). No gate run
  needed a hold in the end; the unit test makes one.

**The stride is not neutral for us.** No striding gives Sod 4.7% more L1
than every 10 steps (the paper found them the same): 389 regrids instead
of 42, refining and coarsening a few cells back and forth, each
preprocessing remap diffusing a little.

**Open: the AMR runs do not stay 1D to round-off** (item 6 of the gate,
gated in Task 41). |v_z| up to 3e-5 (Woodward-Colella), 1.5e-5 (Sedov),
8.7e-9 (Sod); 1e-4 on Sod with Adiff. Traced as far as this:
- the regrids add none (max |v_y|, |v_z| equal before and after each);
- the flags agree across every x-slab at every regrid, so the mesh
  topology stays symmetric;
- on Sod with Adiff a single step (191) takes it from 1e-14 to 1e-6, at
  the rarefaction's head, in a level-2 cell nearly at rest (v_x 2.6e-4);
  the nodes there drift 1e-7 off their y and z lattice positions;
- without the limiter it appears too, earlier, at the shock;
- Task 37's static-AMR Sod (base 100 x 2 x 2) stays 1D to 1e-12, as does
  ctest's half-size Sod-AMR (base 25 x 1 x 1, 1e-12).
So some discrete switch of the step on these meshes amplifies round-off,
as in Task 34's Noh precursor. Next: `--probe` cannot follow an AMR run
(ids change), so run the step at the dumped state of step 190 on a fixed
mesh and probe the cell and its nodes.

**Numbers:** ctest 189 green, 10 new cases: 5 in `test_criteria.cpp`, the
criterion's deck parsing, Sod-AMR by Ao2 against the uniform mesh at half
the gate's size (L1 7.13e-3 against 7.16e-3, at most 620 of 1600 cells),
2 regrid cases in `test_amr.cpp` and the unmoved faces in
`test_remap.cpp`. Extended: the Ao2 deck in the thread-count test, the
energy spike on a refined slab. `benchmark.py`: every reference dump identical, both
producers (8 structured, 7 forest), so the line-source spike changed no
one-layer deck.

## Task 39 — indirect Euler-AMR (2026-12-22)

The driver change is small: in Euler mode the regrid follows the step's
remap, and the regridded mesh becomes the one every later step remaps back
to, with its stencils rebuilt. The gate's Euler items pass
(`vv_catalog.md`, "Euler-AMR against the v0.4 gate"). Choices in
`decisions.md`, "AMR" (Indirect Euler-AMR) and "Numerical failure policy".
Found on the way:

**Alg. 2 moves Euler nodes by an ulp.** A node placed by the forest's
lattice formula (`Forest::mesh`) is not always its coarse cell's corner
mean to the last bit: 1e-16 at x = 0.515 on Sod-AMR, in 3 of 21 regrids.
Each runs a preprocessing remap of round-off volumes, conservative and
harmless. Left as is: snapping would need a tolerance in the regrid, and
placing the forest's nodes by corner means would change every forest dump.

**Woodward-Colella dies in Euler mode, AMR or not.** At the gate's settings
(order-2 hydro and remap) every Euler run stopped at the collision of the
two blast waves: uniform 125 at step 409 (t = 0.0258), uniform 500 x 4 x 4
at t = 0.0274, Euler-AMR at 0.0274 with either criterion. A trace of the
failing cell (125, cell 85, x = 0.684) between step and remap:

| step | after | density | internal energy |
|---|---|---|---|
| 407 | step | 1.00917 | 0.01769 |
| 407 | remap | 1.00918 | 0.01792 |
| 408 | step | 1.01749 | 0.00471 |
| 408 | remap | 1.01751 | 0.00541 |
| 409 | predictor | | < 0 (thrown) |

Its neighbors move at +3.7 (left) and -1.8 (right). It is the last cold cell
between the fronts, and the step compresses it while taking its internal
energy away. The remap adds a little. Hydro order 1 survives (the first-order
nodal solve produces entropy), and so do remap order 1 and 250 x 2 x 2. CFL
0.1 fails the same way, and Lagrange mode at 125 passes. Luca chose to redo
a failed second-order step at first order. Each Euler run then needs
exactly one such step. The policy as built saves only what a step changes
(nodes, velocities, total energies), and its dump is identical to a
first try that copied the whole state. It also checks the retry's result
at once: a step's result is otherwise first checked by the next step's
timestep controller, outside the retry. Sod at CFL 6 showed it: the run
went on with the retry's negative energy and died one step later with a
stale message. A first version retried any `std::runtime_error`, and
ctest's pressure-law test caught it: Kidder's pressure law past t_focus
(a deck error) was retried at first order, which reads the law only at t^n,
and the run went one step further. The step's numerical failures are now
their own type, `NumericalFailure`, and only those are retried.

**The transverse velocity starts in the first step after a regrid** (gate
item 6, open for Task 41). A trace of max |v_y|, |v_z| after each step,
remap and regrid on Sod Euler-AMR: 2.1e-15 after the regrid at step 30,
7.6e-5 after step 31's hydro step, then decaying (4e-9 by step 89), then
1.4e-4 after step 91, right after the regrid at step 90. Task 38's Lagrange
trace found the same jump at step 191, also the first step after a regrid,
which went unnoticed then. `previous_velocity` (the interpolated V_p of new
nodes) is only read at pressure faces, which Sod has none of, so it is not
the cause. The next thing to check is the near-rest switch of SP-V (1e-2 of
the neighbors' largest |V|) in the newly refined cells of mirror pairs.

**Numbers:** ctest 191 green, 2 new cases (Sod Euler-AMR at half size,
the failure policy) and an Euler-AMR deck in the thread-count test.
Gate runs at one thread, 3-4 jobs, loaded machine: Sedov Euler-AMR 3880 s,
Woodward-Colella Euler-AMR 112 s, Sod Euler-AMR 22 s.

## After Task 39: why Woodward-Colella fails in Euler mode (2026-12-23)

Luca asked whether the failure could be solved rather than worked around
(the first-order retry). Traced and fixed in an experiment, recorded here for
Task 39b, which adopts the fix (`backlog.md`). All runs at one thread on the
loaded machine; the experiment's code was not committed.

**Mechanism.** A temporary trace of the failing cell (uniform 125 x 1 x 1,
Euler, order-2 hydro and remap, cell 85 at x = 0.684) through each
second-order stage: the corner values, the second-order nodal velocities and
the cell's internal-energy rate split into its pdV part W_c = -sum_e
P~_g (V_p - V_c) . S_e n_e and its impedance part D_c = -sum_e Z_e
((V~_g - V_p) . n_e) ((V_p - V_c) . S_e n_e), the stage's entropy
production (left corner shown; the right one mirrors it):

| stage | eps | chi_V | V1 (first-order solve) | V_p | V~ | P_cfp | W_c | D_c |
|---|---|---|---|---|---|---|---|---|
| 405 predictor | 0.025 | 0.15 | 0.21 | 0.022 | 0.083 | -0.0016 | 2.0e-8 | -2.6e-8 |
| 406 corrector | 0.0248 | 0.62 | 0.91 | 0.17 | 0.64 | -0.31 | 2.1e-7 | -6.9e-6 |
| 407 predictor | 0.0244 | 0.79 | 1.46 | 0.30 | 1.11 | -0.88 | 3.8e-7 | -3.4e-5 |
| 408 corrector | 0.0054 | 0.70 | 2.99 | 0.36 | 1.63 | -2.06 | 1.3e-7 | -1.0e-4 |
| 409 predictor | < 0 | | | | | | | |

The cell is the last cold one (P = 0.01) between the two smeared fronts,
whose neighbors move at +3.7 and -1.8. Its pressure is a local minimum, so
chi_P = 0, but the velocity limiter's controls span the neighbors' whole
range and leave most of the gradient (chi_V up to 0.85). The gradient comes
from the first-order solve's V_p (V1, about +-1.4), while the second-order
solve moves the same nodes at +-0.3: its neighbors' reconstructions at the
shared nodes are limited toward the cold cell's values. So the cell's
reconstructed corner velocity overshoots its nodes, the corner pressures go
negative (tension while compressed), and D_c drains the cell about 100x
faster than W_c heats it. Negative D_c by itself is normal at second order
(below); dominating W_c is not.

**Options tried** (each a temporary switch):

| change | WC Euler 125 | WC Euler-AMR (Ao2, Adiff) | WC Euler 500 x 4 x 4 | other problems |
|---|---|---|---|---|
| none (two-shock Z, jump from V~) | fails (retry: 1 step) | fails (retry: 1 step each) | fails at t = 0.0274 | |
| acoustic Z = rho a in the second-order solve (the paper's) | passes | passes | passes | Noh collapses at t = 0.02 (Z = 0 in gas at P = 0), Saltzman hangs |
| two-shock Z, jump from V_c | passes | fails (retry: 1 step each) | stopped | breaks the convexity of each node's equation |
| **entropy limiter** (below) | passes | passes | passes | bit-identical where it does not fire |

The two-shock impedance (Task 4b) is what makes the term large here: its
jump is the overshoot itself, so Z = 1.09 against rho a = 0.118. The paper's
acoustic Z drains about 10x less, which probably explains why its runs do
not fail; we cannot use it, because of the cold-gas problems.

**How often the second-order stage destroys entropy** (order 2, the screened
decks; cell-stages counted over the run):

| run | D_c < 0 | D_c < -\|W_c\| |
|---|---|---|
| Sod 200 | 8.3% | 0 |
| Sod 200 x 4 x 4, Euler | 5.8% | 0 |
| Noh 50 | 2.2% | 0 |
| Saltzman 50 | 0.16% | 0 |
| Sedov 30 | 5.6% | 0 |
| Kidder 10 | 67% | 0 |
| LeBlanc layer 225 | 22% | 0 |
| Guderley 50 (to t = 0.9) | 4.1% | 49 of 11.8 M |
| Woodward-Colella 125, Lagrange | 29% | 1 |
| Woodward-Colella 125, Euler | 19% | 10 |

So a "D_c >= 0" limiter would act everywhere; "D_c < -|W_c|" picks out the
pathology.

**The entropy limiter** (experiment): after the second-order nodal solve of
a stage, every cell with D_c < -|W_c| gets chi_V = 0 (its corner velocities
become V_c), and the nodal solve and impedances are redone; repeated until no
cell is added. A cell with chi_V = 0 has D_c = sum_e Z_e S_e ((V_p - V_c) .
n_e)^2 >= 0, as at first order, whatever its nodes do. Results:
- Woodward-Colella Euler: uniform 125, uniform 500 x 4 x 4 and Euler-AMR with
  either criterion reach t_end with no step redone. The limiter fires in 12
  stages per run (1 cell each on the uniform 125, 16 on the AMR and 500
  meshes: a column of 4 x 4). L1 within 0.2% of the retry's (uniform 125
  2.517e-1, Euler-AMR Ao2 9.958e-2, Adiff 9.220e-2).
- Cell 85 no longer cools: eps stays 0.025 until the shock arrives (step
  409), then rises (0.026, 0.031, 0.094, 0.177, 0.236 over steps 409-411).
- Never fires on Sod 200, Sod Euler 200, Noh 50, Saltzman 50, Sedov 30,
  Kidder 10, LeBlanc layer 225: their dumps are bit-identical.
- Fires in 12 stages of Guderley 50 (32 cells; largest density change
  5.7e-3 on a peak of 73.6) and 1 stage of Woodward-Colella 125 in Lagrange
  mode (L1 7.8481e-2 against 7.8479e-2).
- Cost: one extra nodal solve per stage where it fires, and one pass over
  the corners per stage (not measured).

Two smaller findings: the paper's Sod metric reads as an RMS of the
*relative* error. Read that way, ours gives 3.2-3.8% (Lagrange) and 3.4-4.5%
(Euler) against its plateaus of ~3.9% and ~4.9%. The "1.1-1.3%" in
`vv_catalog.md` divides by the left density. And the driver's `StepStart`
(Task 39) duplicates `MovingParts` in `scheme.cpp`.

## Task 39b — the entropy limiter (2026-12-23)

The limiter as specified (`decisions.md`, "Second-order extension",
*Entropy limiter*): after a stage's second-order nodal solve, every cell
with D_c < -|W_c| gets chi_V = 0 and the solve is redone, until no cell is
added. `cell_energy_rate` (hydro) gives W_c and D_c, `limit_entropy`
(scheme) runs the loop, `second_order_fluxes` calls it with SP-V, and the
count goes up through `StageFluxes`, `predictor_corrector_step` and
`scheme_step` (an optional counter, added to only when the step succeeds) to
`RunResult::entropy_limited` and the summary line. A cell's corners are
overwritten with V_c rather than rebuilt with chi_V = 0, which gives the
same values without keeping the gradients. Where no cell is flagged the
stage is the old one, operation for operation, so every such dump is
bit-identical by construction: the benchmark's (both producers) and every
gate run where it does not fire are identical to the previous builds'.
Some runs where it fires are identical too (Guderley 50, Sedov 60): it
acted only on round-off there.

**Not with `"limiter": "none"`.** A first build applied it at every order-2
stage and Taylor-Green (unlimited, the v0.2 smooth test) changed: 5316
cell-stages at 40 x 40 (none at 10 or 20), 107916 at 80, the 40's L1
8.083e-3 to 7.911e-3 and Linf 2.141e-2 to 2.290e-2. The vortex is nearly
divergence-free, so |W_c| is near 0 and the test reduces to D_c < 0, which a
smooth second-order flow has everywhere. The limiter now acts with SP-V only
(None means unlimited). With SP-V Taylor-Green fires it too, 3908 times at
40, and gets slightly better (L1 9.935e-3 to 9.901e-3, Linf 7.55e-2 to
7.32e-2); not a gated run.

**It fires on Saltzman.** The screen had Saltzman 50 only, where it never
fires; Saltzman 100 at order 2 fires it in 186 cell-stages, in the cold gas
the shock runs into: there every corner pressure is 0, W_c = 0, and the test
is D_c < 0, which is right for a cell with no internal energy to lose. L1
3.104438e-2 to 3.104376e-2, the gated 3.104e-2 unchanged; the largest cell
change is 6.1e-4 in density, mid-shock. The producers still match to 1e-10
at order 2 (ctest), so both meshes limit the same cells.

**The failure-policy test needed a new trigger, and the hunt found a gap in
the retry.** It only catches a failure inside the step: the predictor's
state (checked by the corrector's `cell_thermo`) or Newton. A second-order
step whose own result is bad is caught at the next step's timestep
controller, outside the retry, and the run fails. Nearly every candidate
failed that way: Sod at order 2 and CFL 1.93-2.55 (step 2's controller), at
2.6-3.0 both orders tangle the same cell in step 1; LeBlanc at CFL 1.5;
unlimited Noh (step 2) and LeBlanc (step 1809); the 1-2-3 problem never
failed, even at u = 4 (vacuum). A scan of ten decks x CFL 0.5-1.5 x
{sp-v, none} x {Lagrange, Euler} found Woodward-Colella 125 unlimited at
CFL 1.5: the predictor tangles cell 13 in step 1 and leaves cell 14
negative in step 2, both redone at first order, and the run to t = 0.001
takes 0.35 s. Closing the gap (`cell_thermo` on each second-order result,
inside the retry) is noted in `decisions.md` and left for Luca.

**The test's stage, idealized.** Cells 80-90 of Woodward-Colella 125 before
step 408, cut out with outflow ends, reproduce the failing stage to all
printed digits (D_c -8.8e-5 against W_c 5.5e-7), and so do 5 round-number
cells (rho, u, P) = (3.6, 10, 120), (1.4, 2.3, 10), (1, 0, 0.01),
(1.7, -1.5, 3.3), (4.2, -4.8, 25): the middle cell's stage depends on two
neighbours on each side only. On unit cells with walls, D_c = -1.25 against
W_c = 7.9e-3 before the limiter; after it, W_c = 4.4e-4 and D_c = 3.3e-4.

**A threshold on a sum can flip on round-off.** The 1-2-3 problem (u =
+-3.5) on 100 x 2 x 2 limited one cell-stage, one cell of a column of four
that should all be alike; on 100 x 1 x 1 none. The dump was bit-identical
to the build without the limiter, so that cell's reconstruction was V_c to
round-off anyway. Where the limiter acts for real (Woodward-Colella) whole
columns go together (48 cell-stages on 125 x 2 x 2, 12 x 4).

**Re-validation.** The AMR gate in both modes and `convergence.py` (every
family, both orders) on the final binary, one thread per job, 4 jobs on the
loaded machine. Every gated item passes, no run redoes a step, and every
gated number holds to its printed digits except Woodward-Colella
Euler-AMR's ratio, 0.395x to 0.396x. Where the limiter fires (order 2;
"before" is the pre-limiter build, or Task 38's and 39's gate dumps):

| run | cell-stages | effect |
|---|---|---|
| WC 125, Euler | 12 | no step redone (was 1); L1 2.516e-1 to 2.517e-1 |
| WC Euler-AMR, Ao2 / Adiff | 192 / 192 | no step redone (was 1 each); L1 9.939e-2 to 9.958e-2 / 9.215e-2 to 9.219e-2 |
| WC 125, Lagrange | 1 | L1 7.848e-2 held; density changed by up to 1.0e-3 (spike 8.36) |
| WC 500 x 4 x 4, the reference | 32 | spike still at x = 0.7640; density up to 2.3e-3 (peak 8.22) |
| WC Lagrange-AMR, Ao2 / Adiff | 96 / 48 | L1 9.109e-3 to 9.120e-3 / 5.366e-3 to 5.368e-3; ratio 0.116x held |
| Sedov-AMR, Ao2 | 8 | density up to 3.3e-5 (peak 6.18); L1 1.844e-2, shock, cell counts held |
| Saltzman 100 / 200 | 186 / 2466 | L1 3.104438e-2 to 3.104376e-2 / 1.5572760e-2 to 1.5572426e-2; at 200 density up to 1.2e-3 (plateau 4.0), one step fewer |
| Guderley 100, to 0.9 | 94 | from t ~ 0.15, at the shock; L1 at 0.6 4.96785e-2 to 4.96798e-2, at 0.9 6.15471e-2 to 6.15465e-2; shock 0.2584 held; density up to 3.0e-3 at 0.9 (peak 75.5) |
| Guderley 50 to 0.9 / 200 to 0.6 | 17 / 6 | dumps identical (at 200 velocities of ~1e-63 in the cold gas differ) |
| Sedov 60 / 120 | 3 / 5 | 60: dump identical; 120: L1 and peak equal to 12 digits |

It never fires on Sod, Noh, Kidder, LeBlanc (uniform or layered),
Saltzman 50 or Sedov 30, at either order, nor on the gate's Sod runs, Sedov
with Adiff or Sedov Euler-AMR. Against the experiment of "After Task 39":
Woodward-Colella matches it (12 cell-stages on the uniform 125 and 192 =
12 x 16 on each Euler-AMR run, its 12 stages of 1 and 16 cells; the same
L1s to 1 in the fourth digit), but the experiment had Guderley 50 change
by 5.7e-3 at t = 0.9 (32 cells in 12 stages), where this build limits 17
cell-stages and leaves every dump identical. Not traced: the experiment's
code was not kept.

**Cost.** One thread, best of 3, alternating with the pre-limiter build on
a quiet machine, structured mesh, order 2: +1.3% on Sod 200, +1.5% on Noh
200, +1.8% on Kidder 20, where it does not fire (one pass over the face
corners per stage; dumps identical); +4.4% on Saltzman 100 (186
cell-stages, best of 2; a nodal solve per pass).

## Task 39c — the retry checks the step's own result (2026-12-23)

The second-order step now runs into locals (its V_p and its entropy-limited
count), its result goes through `cell_face_vectors` and `cell_thermo`
inside the retry's `try`, and the locals are kept only then. A
`NumericalFailure` from the check restores the step's start and redoes it
at first order, logged and counted like a failure inside the step.
`cell_thermo` reads a const state (reductions only), so on any run the
check either fires, which the log shows ("redone at first order";
`amr_gate.py` reports such a run as a FAIL), or the run is the old one,
operation for operation. In Lagrange mode without AMR it cannot fire on a
run that passed: the next step's `stable_dt`, or the final `write_dump`,
ran the same `cell_thermo` on the same state, and would have failed the
run.

**The trigger: the first candidate.** Sod 100 x 2 x 2 at order 2 and CFL
1.93-2.55, the first of Task 39b's list. On the Task 39b build every one
fails at step 2's controller (cell 201 tangled at 1.93 and 2.0; cell 200
at an internal energy of -1.4 to -16.6 at 2.2-2.55). On this one step 1 is
redone at first order and every one reaches t = 0.2 (192, 198, 231, 339,
782 steps). ctest takes CFL 2 (198 steps, 1.7 s). The test also checks
directly that step 1's `scheme_step` returns and `cell_thermo` on its
result throws, so it keeps testing a failure in the result, not one
inside the step. The Woodward-Colella failure-policy test (unlimited, CFL
1.5) still redoes exactly its 2 steps: the check fires on none of its
later steps.

**Bit-identity.** `benchmark.py`, both producers, one repeat at one
thread: every dump has its reference hash (Guderley 50's intermediate
dumps included). The cost runs' dumps (Sod 200, Noh 200, Kidder 20) are
identical between the two builds too.

**Re-validation.** The frozen binary, one thread per job, 6 jobs on 4
logical CPUs (`amr_gate.py --jobs 3` beside `convergence.py --jobs 3`,
the latter's logs kept through a wrapper): ~3.3 h of wall time, Sedov
Euler-AMR the longest (11338 s). **The check fires in no run.** No log of
the 18 gate runs or the 48 convergence runs (every family, both orders)
has a step redone. Both gates pass, every gated and reported number equal
to `vv_catalog.md`'s to its printed digits (the AMR tables of Tasks 38
and 39 as updated by Task 39b, all 52 L1 values of the convergence
tables), and the entropy limiter's cell-stages are Task 39b's (8, 32, 192,
192, 96, 48, 12, 1). As a direct check on the runs with a remap or a
regrid between the step and the next check, 14 gate runs (all but Sedov's
three and the 500 x 4 x 4 reference: Sod and Woodward-Colella, uniform and
AMR, both modes, Adiff and stride 1 included) were run again on the Task
39b binary: every dump byte-identical.

**Cost.** One thread, best of 3, alternating with the Task 39b build,
structured mesh, order 2, the machine idle but for the desktop (~10% of
4 logical CPUs):

| deck | steps | Task 39b | Task 39c | |
|---|---|---|---|---|
| Sod 200 | 427 | 7.16 s | 7.23 s | +0.9% |
| Noh 200 | 1836 | 10.31 s | 10.59 s | +2.7% |
| Kidder 20 | 456 | 14.36 s | 14.60 s | +1.7% |

Noh pays most, with its many cheap steps; its +2.7% held in each of the
three pairs. Handing the thermo to the next step's controller would save
it in Lagrange mode without AMR; not done (`stable_dt` would need to take
it, in `timestep`, outside this task's files).

## Task 40 — MPI (2026-12-24)

The MPI build (`cmake --preset mpi`, `build-mpi/`) links libsc and p4est
with the system's OpenMPI 4.1.6; `src/sync/` is the only code above the
forest that calls MPI. Each rank holds its leaves and p4est's full ghost
layer in global order, every ghost complete (its shape from its owner),
and computes every local cell and node; what a rank cannot compute exactly
(an external node's V_p, a ghost's SP-V factors, the remap's ghost
gradients and FCR coefficients, a ghost's state after a remap substep, a
regrid's decisions) comes from the owner. Design in `decisions.md`, "MPI
ranks keep one rank's arithmetic".

**The dev package.** `openmpi-bin` (mpicc, mpiexec) was installed but
`libopenmpi-dev` had been removed (configuration kept), so there was no
`mpi.h`; Luca reinstalled it (`docs/SETUP.md`).

**A ghost's volume is its owner's only if its faces are ordered alike.**
A face's nodal vectors are computed in its node order (the barycenter is a
sum over its nodes), and the face belongs to the lower of its cells in
global order. A ghost's face whose other cell is not local was first owned
by the ghost, its nodes in the ghost's order: its volume, density and
impedance could then differ from the owner's by an ulp, and so every V_p
around it. So `Forest::mesh` finds the global owner of such a face (the
leaf across, if the octant level with the ghost across comes first in
p4est's order) and takes its order: the same level, the quarter of a
coarser leaf's split side, or a finer leaf's side. The `[mpi]` test
compares every local cell's face vectors with the whole mesh's, bit for
bit. The coarser case is rare: none of the first hand-made forests had it
(it needs the leaf across to touch none of the rank's leaves, so a
partition boundary between a refined cell's children and its
grandchildren); a search of 400 random three-level forests found it on 1
of them at 2 ranks, 3 at 3 ranks and 4 at 4 ranks. Two of them are in the
test, which checks that all three kinds occur at 2, 3 and 4 ranks.

**A ghost's hanging flag is not exact.** `ForestMesh::node_hanging` of an
external node can miss a cell that is not local. Nothing in the solver reads
it; the test compares it at internal nodes.

**Item 3 of the regrid, level by level.** Its cells moved their
edge-hanging nodes in cell order, each reading its corners as they were;
a corner can be a coarser cell's edge midpoint that item 3 moves too, read
before or after the move depending on which cell comes first. Ranks cannot
follow the global cell order (the coarser cell may be another rank's), and
the coarser-first order is the one where every moved node ends at the
midpoint of its final edge, so item 3 now runs by level, coarsest first,
syncing each level's moves. No dump checked here changed (below).

**Two bugs found by more ranks than cells** (Sod 3 x 1 x 1 with an AMR
region on 4 ranks, now in the Tier 3 test): `Forest::partition` without
data returned early on a rank with no leaf, skipping the transfer the
other ranks ran; and the regrid and repartition took "the run has node
velocities" from the local array, empty on a rank with no cell, so that
rank unpacked the carried data wrongly. The first now has its own
overload; the second is decided over all ranks. The non-collective error
the second raised was caught by the safety net: the run aborted after a
minute instead of hanging.

**Collectives belong to a mesh.** The regrid test compares a regrid on
the ranks with the same regrid of the whole forest on each rank alone
(`Forest::Ranks::ThisRank`). Its counts came out multiplied by the number
of ranks: the regrid's integer sums went over every rank of the program,
which all held the same whole forest. Decisions were unaffected (an any,
min or max of equal values), but a mesh with no partition is the whole mesh
on this rank, and no collective on it should involve another. The
numerical code now calls `sync` through `mesh.hpp`'s wrappers, which go
over the mesh's ranks only: in `hydro_run` every mesh on several ranks has
a partition, so nothing changes there.

**Regrids against one rank.** No gate deck refuses a coarsening or holds a
regrid, so their cross-rank parts (a family blamed by another rank's cell,
the held rings) were first run by two tests: 60 random forests (levels 0-2,
nodes jittered by up to 0.2 of a base cell, whole families flagged to
coarsen, second-order remap, node velocities), and bricks of 2-4 trees bent
200 degrees per tree, whose families' straight coarse cells would invert.
Each regrid and repartition on 2, 3 and 4 ranks equals the whole forest's
on one, stats and every bit of state: 57 random regrids (24 held, 3 failing
with the same message), 18 refusals. A count put in by hand (and removed)
saw another rank report the blamed family 6, 10 and 12 times on 2, 3 and 4
ranks in the bent bricks, and 0, 2 and 1 times in the random forests.

**Nested launches.** The unit tests' main holds a `sync::Session`, so the
process is an MPI singleton, and a `hydro_run` it starts runs as its own
one-rank job; but an `mpiexec` it starts inherits the singleton's `OMPI_*`
and `PMIX_*` variables and exits at once with status 1 and no message. The
Tier 3 tests unset them first.

**Bit-identity.** One repeat each, one thread per rank:

| check | build | result |
|---|---|---|
| `benchmark.py`, structured (Task 26's hashes) | `build/` | 8 of 8 identical |
| `benchmark.py`, forest (Task 34's hashes) | `build/` | 7 of 7 identical |
| the same | `build-serial/` (no OpenMP) | 7 of 7 identical |
| the same, `--ranks 2` | `build-mpi/` | 7 of 7 identical |
| the same, `--ranks 4` | `build-mpi/` | 7 of 7 identical |
| ctest "[ranks]": every forest deck of `decks/` (34, ~30 steps, AMR every 5 steps), the retry, the entropy limiter, 2 ranks x 2 threads, 3 cells on 4 ranks, a failing run | `build-mpi/` | dumps and logs identical on 1, 2, 4 ranks |
| ctest "[mpi]": each rank's mesh against the whole one, bit for bit | `build-mpi/` | 2, 3 and 4 ranks |

The full AMR gate decks against the Task 39c binary on one rank (the
`before` column; dumps and the log's summary line):

| deck | mode | before | 2 ranks | 4 ranks |
|---|---|---|---|---|
| Sod-AMR | Lagrange | 6 s | identical | identical |
| Sod-AMR | Euler | 5 s | identical | identical |
| Woodward-Colella-AMR | Lagrange | 263 s | identical | identical |
| Woodward-Colella-AMR | Euler | 206 s | identical | identical |
| Sedov-AMR | Lagrange | 4025 s | identical (1722 s) | identical (2266 s) |
| Sedov-AMR, to t = 0.1 | Euler | 186 s | identical | identical |

(Times on a loaded machine, not a measure of speed. Sedov Euler-AMR to
t = 1 took 3.1 h on one thread in Task 39c's re-validation; to t = 0.1 it
regrids 58 times, up to 5303 cells.) Sedov-AMR in Lagrange
mode is the heaviest regrid test: 485 regrids, 4849 cells refined and 1597
families coarsened, up to 23853 cells, 484 preprocessing remaps, two levels
of AMR across ranks in a 2D flow. No gate run refuses a coarsening or holds
a regrid; those paths are the unit tests' (above).

**Speed.** Forest benchmark decks, one thread per rank, best of 2, the
machine quiet (load under 1 before the runs, desktop and browser a few
percent), wall time, speedups against the Task 39c binary:

| deck | Task 39c | 1 rank | 2 ranks | 1 rank, 2 threads |
|---|---|---|---|---|
| Sod 200, order 2 | 7.62 s | 7.89 s | 4.29 s (1.78x) | 4.94 s (1.54x) |
| Sedov 60, order 2 | 164.9 s | 166.3 s | 99.0 s (1.67x) | 100.6 s (1.64x) |
| Taylor-Green 80 | 76.9 s | 77.1 s | 47.8 s (1.61x) | 49.6 s (1.55x) |

One rank costs MPI's start-up, ~0.3 s (Sod's CPU time is the same to the
hundredth), and 0.8% and 0.4% on Sedov and Taylor-Green. On this machine's
two cores, two ranks run a little faster than two threads. Four ranks (on
the hyperthreads) were not timed on a quiet machine; every dump above is
identical to its reference.

## Task 40b — the thin slab on the AMR runs (2026-12-24)

On Sod the layers of the AMR runs part in the regrid, not in the hydro
step: on a cell next to a coarser one the remap's least squares read a 1D
profile's curvature as a gradient across the slab, and a refined cell's
children took it. The fit now leaves the coarser cells out (`decisions.md`,
"Remap"), and Sod-AMR's runs, both modes and both criteria, stay 1D to
round-off. Woodward-Colella and Sedov do not, for reasons that are not
AMR's: on any slab more than one cell thick, the remap's FCR (Euler mode)
and SP-V's velocity factor (Sedov) amplify round-off, and Woodward-Colella's
spike accumulates 1e-11 over its 7300 steps even uniform and Lagrangian.
Item 6 is gated in `amr_gate.py` and fails on those four runs (`backlog.md`,
Task 40b: the stop condition and the decisions they need).

**The regrid parts the layers; the step only shows it.** Tasks 38 and 39
traced max |v_y|, |v_z| across each regrid, which the regrid leaves at
round-off. The spread of each column (the cells of one centroid x) tells
otherwise. On ctest's half-size Sod Euler-AMR (2 s) the regrid at step 10
takes it from 3.5e-15 to 1.3e-4 in density and 1.5e-4 in v_x (of max |V|)
at x = 0.555, the one at step 60 to 1.7e-3, both keeping the slab's mirror
symmetry, so no transverse velocity yet; the next hydro step turns the
spread into it (2.7e-16 to 5.7e-6 in step 11), and between regrids it
decays. In the first stage of step 11 the spread is already in the input
(1.6e-5 in density), and every switch of the stage takes one branch across
each column where it matters: SP-V's near-rest test (Tasks 38-39's
suspect; it differs only in cells at rest, whose gradients are 1e-15), the
limiters, the entropy limiter (whole columns or none).

**Least squares through a coarser cell.** At that regrid the four level-1
cells at x = 0.55, next to a level-0 cell at x = 0.58, had a remap density
gradient of (-1.90e-2, -/+8.06e-4, -/+8.06e-4). The one at y = z = 0.01
sees the level-0 cell's centroid at y = z = 0.02 and its wall images at
-0.02: the fit's layer at x = 0.58 is off the cell's axis, and the
profile's curvature (the shock's foot) reads as a gradient across the
slab. A linear profile would fit exactly. Their 16 children (Sec. 5.2: the
parent's reconstruction at their centroids) differ by g_y h/4, the 1.3e-4.
A coarse cell's own stencil is symmetric (its finer neighbors come by
halves of a family), so only the fine side of a level change leaks. In
Lagrange mode the same leak is small on Sod with Ao2 (it refines where the
profile is still flat: |v_z| 9.4e-9 of max |V| at the end) and large with
Adiff (1.1e-4). The paper does the same and sees "a slight loss of 1D in
the shock" in its Euler-AMR Sod (Fig. 22), which it puts down to its least
squares near boundaries.

**The fix.** The fit skips the cells of C(P(c)) of a lower level, with
their images; the limiters' controls and the bounds keep them. An
experiment first left out the members of more than 1.5x the cell's volume,
exact for levels on the Euler mesh (its dumps equal the final build's
there, bit for bit, and on Woodward-Colella Lagrange-AMR too); a volume
cannot tell levels where Lagrangian cells compress, so the build reads
`Mesh::cell_level`, the forest's levels, ghosts included. Uniform meshes
have no coarser cells and the benchmark runs no remap, so every reference
dump is unchanged. Item 6's quantities at the end (the largest |v_z| over
the largest |V|, then the z layers' largest relative density spread):

| run | before | after |
|---|---|---|
| ctest's half-size Sod Euler-AMR (Ao2) | 4.6e-8, 9.8e-6 | 1.6e-15, 8.1e-13 |
| ctest's half-size Sod-AMR, Adiff, Lagrange | 5.2e-6, 1.2e-7 | 3.4e-15, 3.8e-14 |
| the same, Euler | 3.0e-7, 2.4e-5 | 1.7e-15, 1.5e-13 |
| gate Sod-AMR, Ao2 / Adiff | 9.4e-9, 4.5e-6 / 1.1e-4, 9.4e-10 | 1.1e-14, 1.2e-13 / 6.0e-15, 2.0e-13 |
| gate Sod Euler-AMR, Ao2 | 5.0e-8, 3.3e-5 | 4.1e-14, 7.7e-13 |
| gate Woodward-Colella-AMR, Lagrange / Euler | 3.0e-5 absolute (Task 39b) / 2.5e-4 spread | 3.1e-14, 1.7e-11 / 3.5e-8, 8.2e-6 |
| gate Sedov-AMR, Lagrange / Euler | 1.5e-5 absolute / 3.0e-4 spread | 3.9e-5, 1.8e-6 / 1.2e-7, 3.2e-5 |

The half-size runs are ctest's decks; "before" for the gate's Woodward-Colella
and Sedov runs is `vv_catalog.md`'s (Task 39b's re-run, |v_z| absolute).

**Woodward-Colella in Euler mode: the FCR amplifies round-off.** With the
fix its Euler-AMR run still ends 8.2e-6 apart in the z layers (2.5e-4
before), and a uniform 250 x 2 x 2 Euler run without AMR loses its 1D too
(3.6e-5 at the peak, 1.7e-7 at the end): a property of the remap on any
slab more than one cell thick, untouched by the fix and in no other gated
run (the uniform 125 is one cell thick, the 500 x 4 x 4 reference is
Lagrangian). From step 197 (97 on the uniform slab) the column spread
grows tenfold per step next to the left wall, each step's remap doing it.
As the rarefaction arrives, the wall cell is the maximum of internal energy
over its stencil and a pure donor (its low-order value is its old one); the
second-order correction would heat it (the kinetic energy Eq. 17
converts), so the FCR's upper energy bound (Eq. 18) binds with a margin of
round-off: d_c ~ (margin + band) / slope ~ 1e-5, where the margin is the
cell's distance below its column mates, which sit in its stencil. The four
cells of a column took 3.3e-6 to 1.6e-5, and the face coefficient
min(d_c, d_c+) cut the neighbor's momentum correction (2e-3 of the
velocity) by those factors, which the next step fed back. The coefficient
moves by d(margin) / slope, and the slope is weak: the bound feels the
momentum correction only through the kinetic-energy conversion. Two more
switches of the FCR showed up in experiments: the upper bound declared
failed at first order (and dropped) when its margin falls below the band,
where d jumps from ~0 to 1 (a jump of 0.1 within a column at one step), and
the loop that zeroes a cell's coefficient. Counting a margin within the
band as the band took the uniform slab to 2.9e-11, but made the Euler-AMR
run worse (4.6e-4) through those switches. A fix means redesigning our FCR
coefficients (the paper's Eqs. 15-18, ours where it defers to [39]); it
changes every Euler run, the gate's uniform comparators included.

**Sedov: SP-V's velocity factor at a speed maximum.** The fix leaves
Sedov-AMR where it was (|v_z| 3.9e-5 of max |V|, z layers 1.8e-6 apart), and
a uniform 60 x 60 x 4 slab without AMR (cubic cells, the finest of a
half-size Sedov-AMR) does the same, in bursts: 5e-14 to 3e-11 over steps
35-37, 4e-9 to 6e-8 at steps 53-54, 2.5e-6 by step 76, each time the shock
enters a new ring of cells near the axis. At first order, and at second
order without limiter, the slab stays at 1e-14 over the same 120 steps. The
column whose SP-V velocity factor differs most, weighted by what it
changes at the corners, is the diagonal cell next to the axis (r = 0.07),
the fastest of its stencil (|V| 4.8, 4.2 at the shock): its four layers
took chi_V = 0, 1.7e-12, 3.8e-12 and 0 at step 35, and 0, 2.4e-10, 1.2e-9
and 0 at step 36. Barth-Jespersen gives it (hi - ref) / (projected jump),
hi being the fastest of its own column, so the factor is the layers'
round-off over the jump; and SP-V scales the whole velocity gradient by it,
whose part across u = V_c / |V_c| the projected controls do not bound. Each
stage hands the column's round-off back multiplied by |G h| over the
projected jump. An experiment counting a range within 1e-12 of the
reference as none (chi_V = 0 in every layer) keeps the uniform slab at
1.3e-14. It is a threshold, not a fix: the same sensitivity (chi moves by
d(hi) / jump) remains wherever the velocity factor binds on a small
projected jump. A fix changes SP-V (the paper's Eq. 7), so every
second-order run, the benchmark's reference dumps among them.

**Woodward-Colella in Lagrange mode: 1.7e-11 at the spike.** The fix takes
its Lagrange-AMR run's |v_z| from 3.0e-5 (absolute; Task 39b) to 3.1e-14
of max |V|, but its z layers end 1.7e-11 apart at the density spike (x =
0.764, density 8.2) after 7319 steps; the bound was set for the 5233 steps
of Sedov's runs. The spread grows in the hydro steps, steadily (about
1e-15 a step, faster late, in the collision), with no jump; 2 of the 731
regrids raise the largest spread by more than 5%. Without AMR: uniform
250 x 2 x 2, 3657 steps, 1.4e-12; the uniform 500 x 4 x 4 reference, the
AMR run's finest cells, 1.0e-11 (7325 steps), at the spike too. So the
scheme itself, without AMR or a remap, accumulates the bound at
Woodward-Colella's spike. SP-V's experiment above takes the AMR run to
1.0e-11, and leaves the uniform 250 x 2 x 2 where it was.

**Checks.** `test_remap.cpp`: a field curved along a slab of levels 0, 1
and 2 side by side (Sod's 1D slab, Sedov's 2D one) gets each column's
gradient in every cell of the column and nothing across, red before (128 of
634 checks) and green after; the linear-field tests hold on the three-level
mesh. `test_driver.cpp`: the half-size Sod-AMR with Adiff in both modes
holds item 6's bounds (red before: 5.2e-6 and 2.4e-5), and the half-size
Euler-AMR test's 1D check is the bound, no longer 1e-3. ctest: 202 green in
`build/`; in `build-mpi/` the "[ranks]" runs (every forest deck, AMR
included, on 1, 2 and 4 ranks) and "[mpi]" on 2, 3 and 4 ranks (each rank's
`Mesh::cell_level` the whole mesh's) green. `benchmark.py`, one repeat:
structured 8 of 8 and forest 7 of 7 identical to their references.
`convergence.py`'s runs use neither the remap nor AMR, so their dumps are
unchanged by construction. `amr_gate.py`, both modes, on the final binary
(one thread per job, 3-4 jobs on the loaded machine): items 1-4 pass, no
run redoes a step; item 6
holds on Sod-AMR in both modes and fails on Woodward-Colella-AMR and
Sedov-AMR in both. The printed numbers that moved are those of the runs
whose layers parted, the uniform runs being unchanged bit for bit: Sod
Euler-AMR 4.086e-3 to 4.047e-3 (1.101x to 1.091x of the uniform Euler run,
at most 925 cells instead of 855), Woodward-Colella-AMR 9.120e-3 to
8.598e-3 (0.116x to 0.110x; 730 regrids instead of 595, the criterion's
fits being the remap's), Woodward-Colella Euler-AMR 9.958e-2 to 9.938e-2
(0.396x to 0.395x), Sod-AMR 3.650e-3 to 3.651e-3 (1.035x held), Sedov-AMR
1.844e-2 to 1.845e-2 (0.973x held), every bound still met
(`vv_catalog.md`).

## Task 40c — SP-V's velocity factor split along and across V_c (2026-12-24)

SP-V scales the whole velocity gradient by one factor, bounded by the
neighbours' velocities projected on u = V_c / |V_c|. At a cell that is the
fastest of its stencil that factor is its z column's round-off over the
projected jump, and its part across u, which the projected controls do not
bound, goes with it. The split (`"scheme": {"limiter": "sp-v-split"}`,
`decisions.md`, "Limiter: SP-V split") gives that part a factor of its own,
bounded by the neighbours' velocities across u, and leaves SP-V's factor on
the part along u. It is a third limiter value: `"sp-v"` stays the default,
so every reference dump stays as it is.

**The uniform 60 x 60 x 4 slab** (Task 40b's: cubic cells, the finest of a
half-size Sedov-AMR, order 2, 120 steps; item 6's two quantities after each
step from a scratch build, the z layers' largest relative density spread in
an x-y column and the largest |v_z| over the largest |V|):

| step | SP-V | split |
|---|---|---|
| 35 | 5.4e-14, 1.8e-16 | 2.3e-15, 4.7e-16 |
| 37 | 3.3e-11, 1.3e-13 | 1.8e-15, 4.2e-16 |
| 54 | 5.6e-8, 4.3e-10 | 3.3e-15, 5.2e-16 |
| 76 | 2.5e-6, 2.9e-8 | 4.8e-15, 6.7e-16 |
| 120 | 2.5e-6, 2.3e-7 | 5.7e-15, 5.5e-16 |

SP-V's column is Task 40b's to the printed digit. With the split the worst of
the 120 steps is 1.0e-14 and 8.5e-16, within item 6's bounds (1e-11) by
three orders. The diagonal cell next to the axis (x_c = y_c = 0.05, Task
40b's), its four layers at the two stages of steps 35 and 36: SP-V's factor
0, 1.7e-12, 3.8e-12, 0, then 0, 1.1e-11, 2.9e-11, 0, ..., 0, 2.4e-10,
1.2e-9, 0 (Task 40b's); the split's factor along u 0 or 3.8e-15 (0 in three
layers), and across u exactly 1 in all four. The part across u is the hoop
strain of the radial flow (V/r), which the neighbours, turned by the angle
between them, bound with room to spare; SP-V cut it to zero there by a
factor meant for the part along u.

Smaller slabs, 200 steps or to t = 1, worst over the run (layers, |v_z|;
the layers grouped by node average to 1e-8, as in the 60 slab's trace,
which splits a column once its layers move apart, so SP-V's spreads are
lower bounds):

| slab | SP-V | split |
|---|---|---|
| 8 x 8 x 2 | 1.9e-7, 8.4e-9 | 4.1e-15, 2.5e-16 |
| 10 x 10 x 2 (to t = 1, 100 steps) | 1.3e-6, 2.0e-7 | 8.0e-15, 4.1e-16 |
| 15 x 15 x 2 | 1.7e-6, 8.5e-8 | 9.8e-15, 7.5e-16 |
| 20 x 20 x 4 | 8.9e-6, 7.0e-7 | 2.7e-14, 1.4e-15 |
| 30 x 30 x 4 | 8.9e-6, 5.3e-7 | 1.7e-14, 1.6e-15 |

The 10 x 10 x 2 is ctest's case (`test_driver.cpp`, each cell paired with
its column mate by position to 1e-6): SP-V crosses 1e-11 at step 38 and
ends at 2.7e-6 and 2.0e-7, the split at 5.6e-15 and 2.3e-16. The gate's
grouping (centroids to 1e-9) has the same blind spot as the trace's: it
can only read a failing run's spread low, never a passing run's high.

**The gated numbers with the split** (`convergence.py` and `amr_gate.py`
as in a re-validation, `--hydro-run` a wrapper that runs each deck's copy
with `"sp-v-split"` wherever it runs order 2 with `"sp-v"`, on a build
frozen for the runs, its logs kept). Order 1 is untouched by construction;
every order-2 number against `vv_catalog.md`'s:

| run | SP-V | split |
|---|---|---|
| Sod 50 / 100 / 200 | 1.241e-2, 6.850e-3, 3.528e-3 | the same |
| Noh 50 / 100 / 200 | 3.098e-2, 1.562e-2, 7.914e-3 | the same |
| LeBlanc, uniform and layered, 225 / 450 / 900 | (six L1s, shocks) | the same |
| Saltzman 50 / 100 / 200 | 7.041e-2, 3.104e-2, 1.557e-2 | **7.435e-2, 3.294e-2, 1.659e-2** |
| Sedov 30 / 60 / 120 | 1.043e-1, 4.842e-2, 1.896e-2 | 6.190e-2, 3.762e-2, **2.361e-2** |
| Sedov rates | 1.11, 1.35 | 0.72, 0.67 |
| Kidder 10 / 20 / 40 | 2.836e-3, 8.276e-4, 2.315e-4 | **2.837e-3, 8.277e-4**, 2.315e-4 (radii, entropy the same) |
| Guderley at 0.6, 50 / 100 / 200 | 8.511e-2, 4.968e-2, 2.573e-2 | **8.817e-2, 5.025e-2, 2.586e-2** |
| Guderley at 0.9, 50 / 100 | 1.209e-1, 6.155e-2 | 1.203e-1, **6.169e-2** |
| Guderley shock at 0.6, trajectory | 0.2556, 0.2584, 0.2600; 0.0075, 0.0032, 0.0018 | 0.2555, 0.2583, 0.2600; 0.0076, 0.0033, 0.0018 |
| Sedov-AMR, Ao2 (gated) | 1.845e-2, 0.973x | **2.2675e-2, 1.196x** (bound 1.2x) |
| Sedov-AMR, Adiff / Euler-AMR (reported) | 1.896e-2 / 1.086e-1 | 2.361e-2 / 1.122e-1 |
| Sod-AMR, Woodward-Colella-AMR, both modes | (Task 40b's) | the same to the printed digits (WC Euler Adiff 9.217e-2 to 9.216e-2) |

Both scripts' gates pass otherwise: the v0.3 gate (shock bounds, order 2
below order 1, Kidder's radii and entropy, the rates), and items 1-4 of
the v0.4 gate in both modes, no step redone. But Saltzman, Sedov 120,
Guderley at 0.6 and Kidder 10 and 20 are worse beyond their printed digits,
and Sedov-AMR's ratio goes from 0.973x to 1.196x, the bound 1.2x (at most
25001 cells instead of 24721, 5061 steps instead of 5233, as the uniform
120's). The entropy limiter fires more on Sedov (32 cell-stages on
Sedov-AMR, 8 with SP-V; 32 with Adiff and 16 in Euler mode, none with
SP-V) and on the 500 x 4 x 4 reference (34, 32 with SP-V); on the other
gate runs its counts are SP-V's. **The stop condition is reached**
(`backlog.md`, Task 40c): Eq. 7 stays, and item 6 on Sedov is reported,
not gated (Task 40b, decision 1(b)). The split stays a non-default
`scheme.limiter` value, as measured.

**Why: the room across u is a disk.** The split bounds the part across u
by its length, |(I - u u^T) G (x_p - x_c)| <= W, W the largest part across
u of the controls. That bounds its size, not its direction:
Barth-Jespersen's property, no corner value beyond the controls, holds
along u only. A corner may take -W where every control's part across u
is +W, and in 3D the room the controls give in one direction (y) serves
another (z), where they have none. SP-V does not bound the part across u
either, but scales it by chi_V, small exactly where the room is large: at
cells whose u is not the flow's direction, near rest (u the pressure
gradient's, or e_x) or just set moving, at the foot of a shock running into
gas at rest. There the neighbours' velocities are largely across u, so W
is a large share of the jump, and the split passes the gradient's part
across u nearly unlimited where chi_V cut it. Traced with a scratch probe
(each corner's part across u along its own direction e, against the
largest V' . e over C(P(c)), V_c's included):
- *Saltzman 50:* corners beyond every control by 0.1 of the stencil's
  speed or more, over the run: 311410 with the split (260786 at near-rest
  cells), 35368 with SP-V's chi_V on the same gradients (18534). The
  entropy limiter (Task 39b) fires in 632 cell-stages (none with SP-V), all
  at cells whose |V_c| is 1-3% of their stencil's speed, just above the
  near-rest test (u their own direction); 2641 and 11233 at 100 and 200
  (SP-V: 186, 2466). The run takes 745 steps (SP-V: 706); its error is up
  across the whole shocked region, not in one place.
- *Guderley*, cold gas ahead of a converging shock: 15176, 58383, 174664
  cell-stages limited at 50, 100, 200 (SP-V: 17, 94, 6).
- *Sedov 30:* near-rest corners beyond every control by 0.1 of the speed
  or more, 156998 against SP-V's chi_V's 15818. By radius, against SP-V's
  dumps: just outside the shock, r in [1.00, 1.05), the split is worse at
  every resolution (2.67e-2 against 1.55e-2 at 30, 1.86e-2 against 1.33e-2
  at 60, 1.19e-2 against 9.5e-3 at 120), and the gas ahead moves (r in
  [1.05, 1.2): 1.5e-4 against 1.5e-5 at 30, 6.6e-11 against 1.6e-14 at
  120). Behind the shock, the hoop strain the split keeps wins at 30 and 60
  ([0.8, 1.0): 2.7e-2 against 8.0e-2 at 30); at 120 the shock foot
  dominates and that band is worse too (9.6e-3 against 6.4e-3).
No other candidate was tried: the stop condition ends the task at the
first gated number moved for the worse. A bound that keeps the direction
(each corner's part across u, along its own e, within the controls'
range of V' . e, per corner, rotation-invariant) would restore
Barth-Jespersen's property across u too; whether it keeps the slab and the
gated numbers is not known.

**Item 6 on the gate's runs with the split** (|v_z| / max |V|, then the
z layers' spread, at the end; SP-V's, Task 40b's, in brackets):
Sedov-AMR 4.3e-5, 1.5e-10 (3.9e-5, 1.8e-6), Adiff 2.3e-8, 2.8e-10 (2.9e-8,
1.8e-6), Sedov Euler-AMR 1.5e-8, 9.1e-6 (1.2e-7, 3.2e-5);
Woodward-Colella-AMR 2.0e-14, 5.7e-12, within the bound (3.1e-14,
1.7e-11), Adiff 1.7e-14, 1.3e-11 (1.6e-14, 1.4e-11), Euler-AMR 1.2e-9,
1.8e-7 (3.5e-8, 8.2e-6); Sod-AMR within the bound in both modes, as
before.
- *Sedov-AMR, Lagrange, traced* (a scratch build reporting item 6 after
  each step and before each regrid): |v_z| crosses 1e-11 at step 45 and is
  not SP-V's. It is an odd-even mode in z (the four layers +, -, +, -, at
  equal density: the spread stays below 1e-14 to step 103 and crosses
  1e-11 at step 167, |v_z| 4e-9 by then), growing in the
  hydro steps (its largest value the same before and after every regrid
  to step 2260), about 1.45x a step
  from 7e-16 at step 19 and 1.15x by step 45. It lives in level-2 cells at
  rest just ahead of the shock, next to the symmetry walls (x_c = 0.055,
  y_c = 0.005 and its mirror at step 41, |V| below 1e-3 of the largest; no
  coarser cell in its stencil). There u is the pressure-gradient
  fallback, roughly inward, its z component 1e-13 to 1e-9 alternating with
  the layers; the factor along u is 1e-5 to 1e-2, the factor across u 1
  (0.71 and 0.20 as the shock arrives). The disk's room, from the shocked
  neighbours' velocities across that u, passes the z part too. With SP-V
  the same deck has no such mode (|v_z| at most 1.2e-16 at step 30; its
  layers part from step 35 on the diagonal, the speed maximum of Task 40b,
  1.2e-5 by step 80). Why the uniform 60 x 60 x 4 slab does not grow it in
  its 120 steps was not traced. The mode levels off near 1e-8 (steps
  109-2260); at step 2261, the step after a regrid, a new site next to the
  y = 0 wall (x_c = 0.597, y_c = 0.098) jumps to 1.4e-7 and grows linearly,
  1.2e-7 a step, and |v_z| reaches 1e-5 at step 2848. The largest |v_z| is
  the same before and after that regrid, but it would hide a smaller
  disturbance the regrid left at the new site: whether the regrid seeds
  it was not traced. At t = 1 the largest |v_z| (4.3e-5) is on the
  diagonal just behind the shock (r 0.89-0.91), the same odd-even pattern.
  The traced build's final dump is the gate's, bit for bit.
- *Sedov Euler-AMR* (not traced): the largest spread is in the hot core
  next to the walls (r = 0.085, density 1e-3), where Task 40b found the
  remap's FCR amplifying round-off on Woodward-Colella (decision 2).

**Checks.** ctest: 207 of 207 in `build/`; in `build-mpi/`, 5 of 5 (every
forest deck on 1, 2 and 4 ranks, the retry, entropy-limiter, threads and
failures test with a split section, Sedov-AMR and Kidder 10 on 1, 2 and 4
ranks, and the MPI tests on 2, 3 and 4 ranks). The split's ghost sync has
its power: without it the split section fails (5 of its 24 assertions),
with it it passes. `benchmark.py`, both producers: every reference dump
identical (8 of 8, 7 of 7). The frozen build of the re-validation and the
final one give the same Sedov 30 split dump (SHA-256), the line wrapping in
between changing nothing. The machine was suspended from Dec 24 23:20 to
Dec 26 14:23 during the runs, so the runtimes the scripts print for
Guderley 100 and 200 and the Sedov-AMR runs include it: not measurements.

## Task 41 — v0.4 acceptance (2026-12-27 and 28)

On the final build: the source of Task 40c (f68e467; HEAD 2c065d6 changed
docs and `amr_gate.py`'s `GATED_SLAB` only), RelWithDebInfo, i7-7500U.
Three trees rebuilt: `build/` (OpenMP), `build-serial/` (without OpenMP),
`build-mpi/` (MPI and OpenMP). ctest: 207 of 207 in `build/` and in
`build-serial/`, 212 of 212 in `build-mpi/` (every forest deck on 1, 2 and
4 ranks, the retry, entropy-limiter, threads and failures test on 1, 2 and
4 ranks, the partition tests).

**The gate, items 1-4 and 6.** `amr_gate.py --jobs 3 --threads 1`, both
modes: PASS. Its 18 dumps (Sedov-AMR Adiff and the 500 x 4 x 4 reference
included) have the SHA-256 of Task 40b's kept gate dumps, and its output
is theirs line for line but for the runtimes. No step is redone at first
order. 2 h 56 min of wall time, 5.6 h of CPU, side by side with the fresh
report below (6 jobs on 4 hardware threads, so the runtimes it prints are
not measurements: Sedov Euler-AMR 9.0 ks, Sedov-AMR 7.7 ks, Adiff 8.1 ks,
the reference 2.9 ks).

**The report, fresh.** `make_report.py --expensive --fresh --jobs 3`
(started before its v0.4 part was written, so v0.2, v0.3 and
Taylor-Green only): gates PASS, 2 h 46 min of wall time, 4.9 h of CPU.
Its 86 convergence dumps have the SHA-256 of Task 39c's, and every number
of its tables (66) is in `vv_catalog.md`: item 5's "the gated v0.3
quantities agree to their printed digits" holds as in Task 34. Then
`make_report.py --expensive` with the v0.4 part, reusing every dump (5 min:
the two Sod figure scripts run their own decks): gates PASS, the AMR
tables and checks equal to the gate's, all 16 figures written. Seven of
the old ones were last drawn in Task 25, from the structured mesh: the
same curves to the eye, shifted by a few pixels (up to 9% of the pixels
differ, on Noh and Saltzman, whose legends and ticks moved). The other six
are the same bytes.

**Item 7, threads and ranks.** Every dump bit-identical. The benchmark
(`benchmark.py --repeat 1`): the structured producer at one thread gives
Task 26's hashes (8 of 8), the forest producer its reference hashes (7 of
7) at 1, 2 and 4 threads, from `build-serial/` and on 1, 2 and 4 ranks
(`build-mpi/`, one thread per rank). It ran beside the gate and the
report, so its timings are not measurements (Sedov 60 at 4 threads in
767 s against 176 s). The AMR runs, by a scratch script on
`amr_gate.run_all`, in the same six configurations: each run's dump
SHA-256, and its log's AMR summary, entropy-limiter and redo lines,
against the one-thread run of `build/`. In full, against the gate's dumps:
the 14 Sod and Woodward-Colella runs (AMR in both modes with Ao2 and
Adiff, Sod-AMR without striding, the uniform Sod 200 x 4 x 4 and
Woodward-Colella 125 in both modes). Sedov-AMR in both modes to t = 0.1
(752 and 714 steps, 61 and 59 regrids, at most 5093 and 5303 cells),
against one-thread runs of the cut decks. 16 of 16 identical in each
configuration: 1 h 04 min of wall time, two configurations side by side
at up to 2 threads or ranks each, the 4-thread and 4-rank ones alone.

Then Sedov-AMR (Lagrange) in full at 4 threads: identical to the gate's
dump, in 1559 s (26.0 min), no other job running (load average 3.8-4.0,
its own threads; one run, the desktop not paused). Against the uniform
120's 19.5 min at 4 threads (Task 30) that is 1.33x, with up to 24721
cells against 14400 at the same dt.

Why short: the first plan ran the three Sedov-AMR runs in full in all six
configurations, ~9 h, and made no progress overnight: the machine
suspended from 19:43 to 06:01. Luca (2026-12-28): identity checks run
short. A thread or rank difference shows the first time its code path
runs, and the Sod and Woodward-Colella runs regrid far more than Sedov's
first 0.1 (Woodward-Colella Ao2: 730 regrids, 4869 cells refined, 4801
families coarsened, 308 refined at first order). Not checked across
configurations: Sedov-AMR after t = 0.1 except Lagrange Ao2 at 4 threads
(its 8 entropy-limited cell-stages all come after t = 0.1), Sedov-AMR
Adiff, and the 500 x 4 x 4 reference (a uniform forest deck, as the
benchmark's). The chain ran under `systemd-inhibit --what=sleep:idle`.

**What `--expensive` costs now.** The two runs above together: ~3 h of
wall time and ~10.5 h of CPU on 2 cores with 6 jobs. The pool starts the
three Sedov-AMR runs first (`AMR_COST`): at 2.1-2.5 h each with every core
busy, they are the longest runs and set the wall time. With 4 jobs the
same work fits in about the same ~3 h, the 4 hardware threads full either
way; not measured separately.

**The figures** (`plot_amr.py`). Dumps carry no connectivity and no
levels. Each cell's level is read from its centroid's z: the base meshes
are one cell thick and refinement is column-uniform, so a level-l cell
sits at an odd multiple of 1/2^(l+1) of the slab. The script stops if a
centroid matches no level. The Euler mesh's cells are squares on their
lattice, checked to tile the box (to 1e-9 in area). The Lagrangian cells
have moved, so the map draws the Voronoi cells of their centroids
(mirrored across the walls), an approximation of the mesh, said in the
panel's title.

## Task 42 — robust FCR coefficients (2026-12-28)

**The mechanism, on the uniform 250 x 2 x 2 Euler slab** (Task 40b's: the
Woodward-Colella deck, cubic cells, no AMR; 19 s). A scratch build with
switchable variants of the FCR, a per-step trace of item 6's quantities
(each column's z layers, as `amr_gate.py`'s `thin_slab`) and a per-remap
report of the columns whose cells got different coefficients, with the
bound that set each. The baseline (Tasks 36-41's FCR) reproduces Task
40b: the layers peak 3.6e-5 apart at step 121 next to the left wall, end
1.7e-7 apart (|v_z| 1.3e-9 of max |V|); 11280 faces limited, 292 cells
without an upper bound. Every coefficient that differs across a column is
set by Eq. 18's bounds on the corrected internal energy E + H (E the
internal energy remapped, H = K - |P|^2 / 2m the kinetic energy the
momentum projection loses), mostly the upper one, never the density's.

Why: the bound's margin carries E's round-off (eps e: the column's cells
differ by it), but H moves it on the kinetic scale (v . dP). A cell near
rest in hot gas whose correction moves H binds at d = margin / slope with
a slope of order v dP, so d moves by eps e / (v dP), and d scales the
face's momentum correction dP: the momentum moves by eps e / v, a relative
eps e / 2K. The hydro step turns a velocity spread back into a pressure
spread with a factor of about gamma M, so each step multiplies the spread
by about e / K x M ~ 1 / M. That is Task 40b's wall cell: the rarefaction
reaches the left wall, the wall cell is a pure donor at the maximum of rho
eps, near rest, and the minimum of the kinetic energy with its images, so
Barth-Jespersen keeps E's and K's reconstructions flat there but not the
momentum's (its image's is reversed): the momentum correction leaves
without its kinetic energy and heats the cell through H, against the upper
bound with a margin of round-off.

The variants, each on the slab (layers' spread at worst over the run and
at the end; faces limited; E + H below its stencil's minimum, at worst,
relative):

| variant | at worst | at the end | faces | below the minimum |
|---|---|---|---|---|
| baseline | 3.6e-5 | 1.7e-7 | 11280 | 0 |
| 1: the upper bound on E alone | 2.9e-10 | 1.6e-12 | 4109 | 0 |
| 2: both bounds on E alone, and e >= 0 | 3.7e-14 | 1.6e-14 | 0 | 2.5e-3 |
| 3: two coefficients, no fallback | 3.7e-14 | 3.5e-14 | 3352 | 1.4e-3 |
| 4: two coefficients and the fallback (adopted) | 4.1e-12 | 3.9e-13 | 3495 | 1.9e-12 |

(Faces with a correction and a coefficient below 1, as the scratch build
counted them; the source's summary line counts 2770 for variant 4, leaving
out a face cut only in quantities it does not correct.)

1. Bounding E above, not E + H (Eq. 16's form, which first order always
   meets), removes the wall's feedback and every "unbounded" cell, but
   one-step jumps remain (2.3e-13 to 9.7e-12 at step 567, 1.5e-12 to
   2.9e-10 at step 596, x = 0.80), through Eq. 18's lower bound: at one
   such cell K/E = 4.6e-7, E's margin 7.7e-12 of the bound and its
   correction -7.7e-12 (Barth-Jespersen's extrapolation lands on the
   minimum), H_L 1.5e-11 and H's slope -1.7e-11, so d = 0.9596 with the
   column's four cells 8e-5 apart.
2. Both bounds on E alone limit nothing on this run (Barth-Jespersen keeps
   rho and rho eps within their bounds; all the baseline's limiting came
   through H), and the slab stays at round-off, but E + H falls up to
   2.5e-3 below its stencil's minimum where K ~ E.
3. Two coefficients: theta (mass, momentum, kinetic energy) from the
   density, phi (E) with E at most the maximum and E + H at least the
   minimum given theta's H, Zalesak in/out. Round-off throughout; phi
   differs across columns (62 remaps) but moves E by round-off. Eq. 18's
   lower bound is missed where H alone breaks it (284 cell-remaps, whole
   columns, K/E 0.02 to 1.1), by up to 1.4e-3.
4. 3 with Eq. 18's lower bound on theta's corrections, E at first order.
   Eq. 18 holds (1.9e-12 below, the band), the slab within 4.1e-12 at
   every step (|v_z| at most 5.8e-15 of max |V|), the safety loop never
   fires. The fallback binds mostly where K/E ~ 1, well conditioned; once
   at K/E = 6e-5 (x = 0.85, step 1127, d = 0.99167, the column's cells
   1e-7 apart in d), a single step, no feedback.

Variant 4 was agreed by Luca as the first candidate, with the task's
go/no-go (`backlog.md`, Task 42), before any gate run; the source's FCR
reproduces the scratch variant's dump bit for bit.

**Tests.** `test_remap.cpp`: a wall cell's case (a 1D state on 8 x 2 x 2
cubes, hot and near rest at the wall x = 0, moving away; the mesh as a
Lagrangian step leaves it, remapped back), one wall cell's internal energy
raised by 1e-15 relative: the columns' v_x 1.8e-8 of the largest apart
with the old FCR, 1.5e-16 with the new. The conservation test's bounds now
reach as far as the move's substeps do (one C(P(c)) per substep: the wavy
moves take 2, and a cold variant, K > E, which the new FCR needs, meets
its bounds only that far; the old check held on the others by chance),
and check E's upper bound at rest, where H = 0. `test_driver.cpp`: the
uniform Woodward-Colella slab on 125 x 2 x 2 cubes in Euler mode to t =
0.01: red before (|v_y|, |v_z| 4.0e-9 of the largest speed, columns
4.5e-7 apart; 1e-11 crossed at step 65), green after (3.9e-16, 5.4e-15).
The 125 x 1 x 1 Euler run's entropy limiter fires in 11 cell-stages
instead of 12 (steps 405-410, step 405's first stage no longer), and no
step is redone: three tests pinned 12 (its own, the threads' and the
ranks'), now 11.

**The gate** (`amr_gate.py`, both modes, the task's build; 3 jobs at one
thread each, on a loaded machine; Task 41's printout regenerated from its
kept dumps, `--reuse`): **passes**, and the go/no-go holds.

| | Task 41 | Task 42 |
|---|---|---|
| Sod-AMR, Woodward-Colella-AMR, Sedov-AMR (Lagrange) | 3.6506e-3, 8.5978e-3, 1.8454e-2 | the same |
| Sod Euler-AMR / uniform 200 x 4 x 4 Euler | 4.0470e-3 / 3.7103e-3, 1.091x | 4.0383e-3 / 3.7021e-3, 1.091x |
| Woodward-Colella Euler-AMR / uniform 125 Euler | 9.9380e-2 / 2.5172e-1, 0.395x | 9.7110e-2 / 2.4400e-1, 0.398x |
| Sedov Euler-AMR (reported) | 1.0864e-1, symmetry 3.46e-6 | 1.0872e-1, symmetry 2.43e-12 |
| item 6, Woodward-Colella Euler-AMR (Ao2 / Adiff) | 3.5e-8, 8.2e-6 / 4.9e-9, 3.8e-7 | 4.2e-14, 2.4e-12 / 5.1e-14, 2.3e-12 |
| item 6, Woodward-Colella-AMR (Ao2 / Adiff) | 3.1e-14, 1.7e-11 / 1.6e-14, 1.4e-11 | 1.7e-14, 8.5e-12 / 1.5e-14, 1.1e-11 |
| item 6, Sedov Euler-AMR | 1.2e-7, 3.2e-5 | 2.7e-9, 1.8e-12 |

Every gated Lagrange L1 holds to its printed digits (their preprocessing
remaps run the FCR too: the dumps differ by round-off), and the Euler ones
drop, comparators included; each ratio holds its bound. Items 1-4 pass in
both modes, no step redone, every cell-count bound held (at most 925 and
1658 cells in Euler mode, as before). Item 6 holds on Woodward-Colella
Euler-AMR, so it is gated there again (`GATED_SLAB`, as the backlog's
Task 42 set). Woodward-Colella-AMR Ao2 comes within the bound in Lagrange
mode, Adiff not quite, as the scheme's own 1.0e-11 at the spike: reported,
per Luca's decision 3 of Task 40b. Sedov Euler-AMR's layers come to
round-off in density, but |v_z| stays at 2.7e-9 (SP-V's mechanism; Sedov
stays reported). The FCR summary in Euler mode: faces limited 2193 (Sod
Euler-AMR, 3964 before), 8205 (Woodward-Colella Euler-AMR, 50388), 2583
(Sedov Euler-AMR, 27934); cells whose mass and momentum Eq. 18's fallback
limited 16-1095 per run; **no cell zeroed in any run**. Entropy limiter:
Woodward-Colella Euler-AMR 192 cell-stages on each run (208 and 176), the
uniform 125 Euler 11 (12). The uniform Sod 200 x 4 x 4 Euler run's
columns end 1.8e-14 apart (1.3e-13).

**Other checks.** ctest: 209/209 (`build/`), 209/209 (`build-serial/`),
214/214 (`build-mpi/`, the ranks' tests included). `benchmark.py
--repeat 1 --threads 1`: every structured (8) and forest (7) dump equal to
its reference hash; none of those decks remaps. Threads and ranks: the
gate's 12 Sod and Woodward-Colella runs that remap, in full, and Sedov-AMR
in both modes cut to t = 0.1 (752 steps, 717 in Euler mode, whose 16
fallback cells all come before 0.1), by a scratch script on
`amr_gate.RUNS`: dump SHA-256 and summary lines at 2 and 4 threads, from
`build-serial/` and on 1, 2 and 4 ranks, 14 of 14 identical to `build/`
at one thread in each configuration, whose full runs give the gate's
dumps (78 min, the one-thread configurations three at a time, then 2
threads beside 2 ranks, then 4 threads and 4 ranks alone). Redrawn from the gate's
dumps: `profiles_sod_amr.png`, `profiles_woodward_colella_amr.png`,
`sedov_amr.png`, and `profiles_sod_euler.png` (its own run); their
captions' numbers hold (the contact over 6 cells in Euler mode, 1 in
Lagrange; Euler-AMR's Sedov peak 4.65) but for Woodward-Colella's 11.3x
(11.6x).

## Task 43 — the velocity gradient's part across V_c at a speed maximum (2026-12-28)

**The screen** (before the go/no-go was set; each candidate as `"sp-v-split"`
in a scratch build with Task 40c's per-step trace of item 6, the decks
copied with `"sp-v-split"` wherever they run order 2 with `"sp-v"`, logs
kept). Item 6 on the two slabs as the worst over the run (the z layers'
relative density spread, then |v_z| over the largest |V|); L1 as
`convergence.py`'s, with the entropy limiter's cell-stages in brackets:

| run | SP-V | Task 40c (disk) | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| 10 x 10 x 2 slab | 1.3e-6, 2.0e-7 | 8.0e-15, 4.1e-16 | **9.7e-7, 1.2e-4** | 5.6e-15, 5.4e-16 | 6.9e-15, 5.3e-16 | 7.1e-15, 4.7e-16 | 5.5e-15, 4.4e-16 |
| 60 x 60 x 4 slab | 2.5e-6, 2.3e-7 | 1.0e-14, 8.5e-16 | **2.4e-3, 5.3e-3** | 1.0e-14, 5.5e-16 | 1.3e-14, 7.3e-16 | 8.4e-15, 5.4e-16 | 1.0e-14, 9.5e-16 |
| Saltzman 50 | 7.041e-2 (0) | 7.435e-2 (632) | 6.331e-2 (0) | 5.575e-2 (**1195**) | 5.556e-2 (0) | 5.528e-2 (0) | 5.506e-2 (0) |
| Sedov 30 | 1.043e-1 (0) | 6.190e-2 | **1.358e-1** | 9.395e-2 (160) | 9.490e-2 (0) | 5.518e-2 (0) | 5.564e-2 (1) |
| Guderley 50 at 0.6, 0.9 | 8.511e-2, 1.209e-1 (17) | 8.817e-2, 1.203e-1 | | **1.277e-1, 2.154e-1** (5251) | **1.277e-1, 2.151e-1** (52) | 8.818e-2, 1.203e-1 (124) | 8.817e-2, 1.203e-1 (14) |
| Kidder 10, 20 | 2.836e-3, 8.276e-4 | 2.837e-3, 8.277e-4 | | | **4.222e-3, 2.967e-3** | 2.836e-3, 8.277e-4 | 2.836e-3, 8.277e-4 |

1. *The first candidate as written:* each corner's part across u, along
   its own direction e = w / |w| (w = (I - u u^T)(grad V)_c (x_p - x_c)),
   within the controls' room max (V' - V_c) . e, the cell's factor the
   least over its corners (Barth-Jespersen's form). Saltzman is better than
   SP-V, but the slabs part within two steps: the blast cell (the diagonal
   cell at the origin) goes from |v_z| 3e-13 after step 2 to 1.2e-5 after
   step 3. On the diagonal the hoop strain is zero at two of the cell's four
   corner columns, so there w is round-off, partly along z, where the
   controls have only round-off room: the ratio is round-off over
   round-off, any number in [0, 1], and the least over the corners puts it
   on the hoop strain of the other corners. Barth-Jespersen has the same
   weakness at an extremum, where SP-V's own came from (Task 40b).
2. *One factor per corner:* each corner's part across u limited on its
   own, so its limited value, min(|w|, room) e, depends on that corner
   alone and is round-off where w is. The slabs hold. But the entropy
   limiter fires in 1195 cell-stages on Saltzman 50 (none with SP-V), all
   (traced) at cells whose |V_c| is at most 1e-2 of their stencil's speed,
   2 to 4 cells ahead of the shock, in cold gas (P 1e-20 to 5e-8): there u
   is the pressure-gradient fallback, a direction set by round-off
   pressures, and the corners keeping their part across u where SP-V's
   factor cut the part along it make entropy. Guderley 50, whose cold gas
   ahead of the converging shock is the same, is 50% worse (5251).
3. *Eq. 7 near rest:* where u is a fallback (SP-V's near-rest test, Task
   22b), every corner takes chi_c(V). Saltzman's and Sedov's firings go to
   0, but Kidder fails its gate (entropy 7.95e-2 and 0.178 at 10 and 20,
   bound 1e-2; L1 2.967e-3 against 8.276e-4 at 20) and Guderley is
   unchanged. Kidder's worst cells are next to its sector walls (theta
   below 5 or above 85 degrees). A symmetry wall has no cells beyond it,
   so at a wall cell's corner on the wall the part across u (the hoop
   strain, which brings the velocity's normal component from V_c's to the
   wall's zero) points where no control has room, and is cut: the corner
   keeps V_c's normal velocity, a first-order error at every wall corner,
   every step. SP-V never cut it there (the projected controls of a radial
   flow are symmetric about the wall), nor did the disk.
4. *The cell's own mirror image across each symmetry face* among the
   controls (its face neighbour in the mirrored flow): Kidder back to
   SP-V's (2.836431e-3 against 2.836137e-3 at 10, 8.276648e-4 against
   8.276486e-4 at 20, entropy 1.948105e-2 and 9.966426e-3 against
   1.948102e-2 and 9.966422e-3), Sedov 30 47% below SP-V. But Guderley's
   rays part (3.0e-5 at 0.6, 2.2e-16 with SP-V; 4379 steps against 3930): a
   wall cell's room lacks the mirrors of its wall-column neighbours, which
   an interior cell's room has in its ring neighbours, so where the bound
   binds the wall cells differ from the interior.
5. *The mirrored stencil:* the mirror images of every cell of C(P(c)) with
   a node on the symmetry face (c's neighbours in the mirrored flow).
   Guderley's rays 1.7e-16 apart, 3978 steps, the entropy limiter in 14
   cell-stages (SP-V 17); Kidder as candidate 4; the slabs hold.
   Candidate 5 also screened: Sod 50 and Noh 50 as SP-V (1.241e-2,
   3.098e-2), Saltzman 100 2.777e-2 (SP-V 3.104e-2; 159 cell-stages, SP-V
   186), Sedov 60 3.979e-2 (SP-V 4.842e-2; 4, SP-V 3; shock 0.9956, SP-V
   0.991), Guderley 100 to t = 0.6 5.026e-2 (SP-V 4.968e-2, shock 0.2583,
   SP-V 0.2584).

**Guderley at t = 0.6**, the one loss of candidate 5 in the screen: +3.6% at
50, +1.2% at 100, the disk's numbers to four digits (Task 40c had +0.5% at
200), while at t = 0.9 it is 0.5% better (1.203e-1). By band at 0.6 the
error is up everywhere behind the shock (r in [0.28, 1]), not at it.
Against SP-V's run the density differs by 1.2e-3 (L1) at t = 0.1 and by
5.5e-3 at 0.6, the part within 0.04 of the shock staying about 3e-4: the
shock cell, the speed maximum behind a converging shock, keeps its hoop
strain where SP-V drops the whole gradient, and leaves a slightly
different state behind it. No defect was found there; Luca set the
go/no-go with this trade in view (`backlog.md`, Task 43).

**Tests red on the variants they guard against** (`test_limiter.cpp`,
the source's limiter with one change at a time, in a scratch build): with
no near-rest rule only "near rest, Eq. 7 on the whole gradient" fails; with
no mirror images only "a symmetry face's mirror images are controls"; with
the least over the corners (candidate 1) or the disk (Task 40c), "a corner
whose part across u is round-off limits only itself", "each corner within
the controls along its own direction", the mirror test and the
pressure-boundary test. The per-corner ghost sync is needed: without the
corners' factors in it the ranks section of the split fails 5 of its 24
assertions, with them it passes.

**The re-validation** (candidate 5 in place of SP-V: the source build,
frozen, `convergence.py --jobs 3` beside `amr_gate.py --jobs 3 --threads
1`, both through a wrapper that writes each deck's `"sp-v-split"` copy and
keeps its log; 19:34 to 09:22, the laptop asleep 20:11 to 06:56). No step
redone in any run. `convergence.py`'s gate passes. Against SP-V's printed
numbers (`vv_catalog.md`), order 2:

| run | SP-V | candidate 5 | |
|---|---|---|---|
| Sod, Noh, LeBlanc (both meshes), 3 sizes each | | the same digits | shocks too |
| Saltzman 50 / 100 / 200 | 7.041e-2, 3.104e-2, 1.557e-2 | 5.506e-2, 2.777e-2, 1.376e-2 | -22%, -10.5%, -12% |
| Sedov 30 / 60 / 120 | 1.043e-1, 4.842e-2, 1.896e-2 | 5.564e-2, 3.979e-2, **2.630e-2** | -47%, -18%, **+39%** |
| Kidder 10 / 20 / 40 | 2.836e-3, 8.276e-4, 2.315e-4 | 2.836e-3, 8.277e-4, 2.315e-4 | entropy at 40 5.01e-3 |
| Guderley at 0.6, 50 / 100 / 200 | 8.511e-2, 4.968e-2, 2.573e-2 | 8.817e-2, 5.025e-2, 2.586e-2 | +3.6%, +1.1%, +0.5% |
| Guderley at 0.9, 50 / 100 | 1.209e-1, 6.155e-2 | 1.203e-1, 6.169e-2 | -0.5%, +0.2% |
| Sedov-AMR, Ao2 / Adiff | 1.8454e-2 (0.973x) | **2.5096e-2 (1.324x)**, 2.6305e-2 (1.387x) | bound 1.2x |
| Sedov Euler-AMR (reported) | 1.0872e-1 | 1.1257e-1 | +3.5% |

Order 1 is SP-V's to every digit (no limiter). Sedov 120 has 4959 steps
(SP-V 5233), shock 0.9994, peak 6.175 (6.179); the entropy limiter fires in
33 cell-stages there, 130 on Guderley 100 (SP-V 94), 666 on Saltzman 200.
Sedov-AMR's Adiff run refines the whole quarter plane and gives the
uniform 120 run's L1 to five digits.

**Where Sedov 120 loses** (`tools/sedov_bands.py` in the scratchpad,
against Task 39c's kept SP-V dump and Task 40c's split dump): by radius
band, |rho - rho_exact| V / L_z, SP-V, Task 40c, candidate 5:
[0.8, 0.98) 3.4e-3, 6.0e-3, 7.1e-3 (a deficit, SP-V's mostly); [0.98, 1) 3.0e-3,
3.7e-3, 4.0e-3; [1, 1.02) 9.5e-3, 1.18e-2, 1.32e-2 (all an excess, mass
ahead of the exact shock); inside 0.8 below SP-V's. By angle the loss is
everywhere, near the axes (behind the shock, per degree, 2.3 to 6.6;
ahead 8.9 to 14.9) and on the diagonal (6.7 to 9.2; 14.3 to 17.4): not
the walls' mirror images. At 60 candidate 5's error is largest near the
axes behind the shock (21 per degree against 2.4 on the diagonal), but
below SP-V's overall. Keeping the shock cell's hoop strain, the change
that helps at 30 and 60, leaves a broader shock foot and a lighter shell
at 120; no defect was found.

`amr_gate.py`, diffed against Task 42's output (SP-V, the same gate):
only Sedov's lines differ, beyond round-off in the conservation figures
and item 6. Its one failure is Sedov-AMR's L1 (above). Every Sod and
Woodward-Colella L1, cell count and regrid count is SP-V's. Item 6:
Sedov-AMR's layers within the bound (1.8e-11, SP-V 1.8e-6) but |v_z|
4.1e-5 (SP-V 3.9e-5), not traced; its Adiff run 1.9e-9, 1.7e-11 (2.9e-8,
1.8e-6); Sedov Euler-AMR 3.5e-9, 1.8e-12 (2.7e-9, 1.8e-12);
Woodward-Colella-AMR in Lagrange mode 2.1e-14, 1.2e-11 (8.5e-12), the
uniform 500's 2.2e-11 (1.0e-11), both reported; Woodward-Colella
Euler-AMR 4.5e-14, 2.1e-12, within the bound (gated).

**The go/no-go is not met** (Sedov 120 +39% where 5% was the bound, and
Sedov-AMR over its gate bound), so by the stop condition the split is
removed and Eq. 7 stays. Candidate 5's code was never committed; this
section and `decisions.md` ("Limiter: SP-V split") describe it. The removal:
`src/hydro/{limiter,gradients,scheme}.{hpp,cpp}`, `src/io/deck.cpp` and
`tests/unit/test_limiter.cpp` as at f68e467's parent (no later commit
touched them); `tests/unit/test_driver.cpp` without Task 40c's slab test
and ranks section, `"sp-v-split"` now rejected. Checked:
- SP-V dumps byte-identical to the Task 42 build (HEAD, built in a
  scratch tree), with the same summary lines, in 14 runs at one thread (16
  dumps): Sod 100, Noh 100, Saltzman 50, Sedov 30 and Kidder 10 at order
  2, Sedov 30 at order 1, LeBlanc layered 225, Guderley 50 to t = 0.3 (its
  dumps at 0.1 and 0.2 too), Taylor-Green unlimited, Sod and
  Woodward-Colella Euler-AMR, Woodward-Colella-AMR to t = 0.019, Sedov-AMR
  in both modes to t = 0.1;
- `benchmark.py --repeat 1 --threads 1`: structured 8 of 8 identical,
  forest 7 of 7;
- ctest 204 of 204 in `build/` and `build-serial/`, 209 of 209 in
  `build-mpi/` (Task 42's 209 and 214 less Task 40c's four limiter
  cases and its slab test);
- threads and ranks: Sedov-AMR to t = 0.1, Kidder 10 and
  Woodward-Colella Euler-AMR at 2 and 4 threads, from `build-serial/`
  and on 1, 2 and 4 ranks (`build-mpi/`), against `build/` at one thread:
  dump and summary line the same in 18 of 18.

## Task 44 — v0.5 planning measurements (2026-12-29)

A planning task, no code: these runs used the HEAD build (`build/`,
Task 43's source) on scratch decks, kept in the scratchpad, not the repo.

**What a 3D step costs.** Sedov at order 2 (SP-V) on the forest, run to
20 and to 60 steps (`time.max_steps`), the difference over 40 steps, so
start-up is excluded. The slab is v0.3's Sedov 120 (120 x 120 x 1,
14,400 cells); the 3D run is the thesis's cube (Sec. 3.5), 40^3 on
[0, 1.2]^3 (64,000 cells), the energy 0.106384 in the origin cell as a
pressure region, `(gamma - 1) E / V`:

| Run | Cells | 1 thread, us per cell-step | 4 threads | Peak RSS |
|---|---|---|---|---|
| Sedov 120 slab | 14,400 | 29.3 | 17.5 | 57 MB |
| Cube 40^3 | 64,000 | 29.5 | 18.6 | 205 MB |

So a cell costs the same in 3D as in a slab, though a slab has ~2 nodes
per cell and 3D ~1, each node then with 8 cells around it instead of 4.
Memory: (205 - 57) MB over (64,000 - 14,400) cells, ~3.0 KB per cell
(Task 28's live heap was 2.6 KB per cell on the slab). The desktop's
load (~1.3) may put the 4-thread numbers a few percent high, within
Task 26's ~5% noise; the comparison holds, both measured alike.

**The cube at 20^3 to t = 1** (one thread each, the two orders side by
side): both reach t = 1, no step redone, no entropy-limited stage logged:

| Order | Steps | Wall | Shock (densest cell) | Peak density | L1 over the octant |
|---|---|---|---|---|---|
| 1 | 332 | 24.5 s | 0.989 | 4.13 | 1.381e-1 |
| 2 | 340 | 83.8 s | 0.993 | 4.95 | 1.242e-1 |

L1 against ExactPack's `Sedov(geometry=3, eblast=0.851072)` at t = 1
(its shock at r = 1, peak 6.000, the mass inside r = 1 within 2e-5 of
4/3 pi, checked), at each centroid's radius |x_c|. The axis row's peak
density (4.00, 4.75) above the diagonal's (3.88, 4.23) at both orders,
one cell's width from the axes and the diagonal. Order 2's last dt,
3.7e-4 against order 1's 5.3e-3, looked like a squeezed cell: it is the
final step cut to land on t = 1 (dt 6.9e-3 just before). The dumps carry
no connectivity, so the thesis's node crossing on the axes is not
looked for here; Task 46's.

**Constants derived** for `decisions.md`: the eighth sphere's E =
0.851072 / 8 = 0.106384; the shell Kidder's t_foc = 0.2543457 (thesis Eq.
3.12, gamma = 5/3, its 0.254345), tau_1 = 0.2202699 (the thesis prints
0.220263), tau_2 = 0.2518023, P0 = 2^(5/3) = 3.174802 outside, the
boundary law's exponent -5. The eighth-sphere layout of `decisions.md`
(the cube one cell, sector layers at levels 0, 1, 2, 2, 3) has 1948
cells at 20 x 64, 15,584 at 40 x 128, 124,672 at 80 x 256; the shell
12 n^3 cells.

## Task 45 — cylindrical problems in 3D (2026-12-29)

**The runs.** `scripts/cylindrical_3d.py` (new) on `build/`'s binary,
frozen to the scratchpad (Task 44's source), with `--work` and the
decks, dumps and logs kept there. 20 runs from 11:56 to 14:28 (2 h 32
min of wall), in three chains side by side on this 2-core machine (the
desktop's load ~1.5 besides): Guderley 100 at order 2 on 4 layers at 2
threads (2 h 32 min); the other runs at one thread each. Wall times (one
thread, slowed by the contention):

| Run | Slab | 4 layers |
|---|---|---|
| Kidder 10 / 20 / 40, order 1 | 1 / 9 / 58 s | 3 / 32 / 235 s |
| Kidder 10 / 20 / 40, order 2 | 3 / 30 / 198 s | 10 / 103 / 858 s |
| Guderley 50 / 100, order 1 | 74 / 1096 s | 278 / 4215 s |
| Guderley 50 / 100, order 2 | 299 / 4637 s | 1199 / 9120 s (2 threads) |

A 4-layer run costs 3.3-4.3x its slab's at one thread, the cells 4x.
No step redone at first order in any run. Entropy-limited cell-stages:
none on Kidder or at order 1; Guderley 50 and 100 at order 2, 17 and 94
on the slab, 95 and 288 on 4 layers (4 identical layers would give 68
and 376). The script's first full read failed on Guderley 100's z
columns, grouped by centroid to 1e-7 when the layers had drifted 7e-6
apart: on the structured mesh they are grouped by index now (`i + nx (j
+ ny k)`). Results in `vv_catalog.md`, "Cylindrical problems in 3D";
Kidder's gate passes, and every Guderley number equals the slab's but
order 2 at 100.

**`convergence.py`** keeps each fresh run's log beside its dump (the
redone-step and entropy-limiter counts were lost before), and `run_one`
takes a deck family, `<problem>_z4` measured as `<problem>`.

**Tracing Guderley 100 at order 2** (scratch decks in the scratchpad,
not the repo; one thread):
- *Where and when.* The z-layer density spread over the dumps: 5.6e-14
  (t = 0.1), 2.6e-10, 3.7e-8, 2.8e-8, 1.8e-3 (0.5), 1.5e-3, 1.2e-4,
  1.1e-4 (0.9). At t = 0.2 the layers differ from the slab only at i =
  39-51 of 150, behind the converging shock (at i = 38), most
  at i = 45-46 (1.4e-9), the sign alternating with j, layers 0 and 3 (at
  the walls) against 1 and 2: symmetric about the mid-plane, as the
  round-off is (V_p's z component exactly 0 on a wall, round-off on an
  interior face).
- *Probes* (`--probe`, the 4 cells of column (45, 20) and the slab's
  cell, to t = 0.2): 1.5e-13 to 2.0e-12 at step 145 (t = 0.173), 3.4e-12
  to 6.6e-10 at step 161 (t = 0.1905), level between; each layer ~3e-10
  from the slab at once. Discrete events, not a growing mode. Cut runs to
  t = 0.17, 0.18 and 0.2: 143, 152 and 170 steps on both meshes, no
  entropy-limited cell-stage. The slab's cells fastest of their 3 x 3
  stencil (moving ones) are at i = 42 and 45 at t = 0.17, 43 at 0.18,
  40 and 43 at 0.2.
- *Eq. 7's factors* (a scratch build of HEAD printing chi_P and chi_V
  for i = 40-50, j = 18-22, every stage; its dumps byte-identical to the
  frozen binary's): at step 161's second stage the slab's chi_V at i =
  45, j = 18-22 is exactly 0 and the layers' 0 to 6.7e-6, each layer its
  own (j = 20: 3.7e-6, 3.5e-8, 0, 3.7e-6), chi_P ~1e-11 against 1e-8 to
  1e-7; at step 162 the neighbours (i = 44) follow in chi_P. The earlier
  0-or-1 mismatches (steps 5-21, i = 40-41) are at near-rest cells ahead
  of the shock, where the gradient is ~0 and the factor changes nothing.
  So at a speed maximum Barth-Jespersen's max a_i - d is exactly 0 on the
  slab (the cell's own value among the controls) and the round-off eps
  of a z neighbour's speed on 4 layers, and chi_V = eps / max_j (b_j - d)
  scales the whole velocity gradient, the hoop strain with it: Task
  40b's amplification, which Task 43 could not remove at an acceptable
  cost.
- *Controls* (the slab with its round-off moved, nothing in z to
  couple): shifted to z in [0.06, 0.08], Guderley 100 at order 2 in full
  (2 threads, 37 min): 15044 steps, every printed number (L1 at 0.9
  within 3e-11, relative), density within 1.6e-13 of the slab's up to t
  = 0.7 and 5.5e-10 at 0.9, 76 entropy-limited cell-stages (94); the same
  at 50 (z in [0.12, 0.16]): 6.2e-14 at 0.9, 21 cell-stages (17), every
  printed number. Rotated to theta in [30, 120] degrees, to t = 0.2:
  2.8e-13 at both limiters. The entropy limiter's count moves with
  round-off (near-rest cells, D_c and W_c both ~0) without consequence.
- *Unlimited gradients* (`"limiter": "none"`, to t = 0.2): Guderley 100 on
  4 layers parts from its slab by 6.0e-7 (spread 1.1e-6), more than with
  SP-V, while the shifted and rotated slabs stay at 1.2e-13 and 2.8e-13.
  Planar Noh 100 (structured, order 2, to t = 0.6) on 4 layers in y and
  in z: with SP-V both at round-off (layer spread 4.7e-14 in y, 2.7e-14
  in z), unlimited both 6.0e-6 and 7.0e-6. So the order-2 path treats z as
  y; in Guderley the z layers and the sector's theta are not alike (the
  cells shrink in r and theta, not in z).

No defect in z, so no solver change: Guderley stays reported, its
departure at 100 explained. The Kidder runs show nothing of it (9.6e-12
at 40, order 2, the closest to the 1e-11 bound).

**ctest** adds "Kidder 10 on 4 z layers is its slab": both orders, each
layer's cells matched to the slab's by centroid (within 1e-12), density
within 1e-11 relative and velocity within 1e-11 of the largest speed
(measured 8.4e-14 and 1.4e-13, 4.9e-15 and 4.1e-14; |v_z| 1.1e-15 and
3.8e-14); 32 s at one thread under load.

## Task 46 — Sedov on the cube (2026-12-29)

**The point spike.** `initial.energy_spike` takes `"energy"` (a total
energy into the cells with a node at the point, in 3D) in place of
`"energy_per_length"`. The line source's path is unchanged (its
two-argument `hypot`, its energy computed as before), so no existing
deck moves: ctest 206 of 206 in `build/`, the reference hashes included.

**The oracle, and a flaw in v0.3's.** ExactPack's Sedov (`_run`)
evaluates the solution on its own grid, `npts = 3001` points on [0,
max(r)], and interpolates linearly to the points asked for. A point
between its last grid point behind the shock and its first ahead gets a
value interpolated across the jump: in `tests/oracle_data/sedov.json`
(v0.3's cylindrical oracle, asked every 0.001 on [0, 1.7], its grid
every 5.7e-4) the sample at r = 1 is 2.46 where the solution is 6.00.
The spherical solver alike: r = 0.9999 gives 2.49 among points asked up
to 1.0000001 (past the shock), and r = 1 gives 6.000 among points ending
at 1. So `sedov_sphere.json` is sampled at
ExactPack's own points, `linspace(0, 2.1, 3001)`: the density rises
monotonically to 5.950 at r = 0.9996, the last point before the shock at
1.00000003, and the mass inside the shock is 4/3 pi r_s^3 within 2e-5
(the trapezoid closed with the strong-shock 6 at the shock).
The flaw's effect on v0.3, measured on Task 39c's dumps (the v0.3 table's,
L1 1.896e-2 at 120, order 2) against a cylindrical profile at ExactPack's
own points (`linspace(0, 1.7, 3001)`): order 1 +0.0%, +1.95%, +4.02% at
30, 60, 120; order 2 +5.54%, +3.83%, +1.80%. Only the cells whose
centroid radius is in (0.999, 1] are affected (0, 8, 28 at order 1; 6, 8,
56 at order 2). Order 2 stays below order 1 at every size and the L1
falls with resolution at both orders; the shock radius doesn't use the
oracle. v0.4's Sedov-AMR (Task 41's 4-thread dump) goes from 1.8454e-2 to
1.9070e-2, 0.973x to 0.988x the uniform 120's (bound 1.2x). The file is
left as it is: regenerating it re-prints v0.3's Sedov table and v0.4's
ratio, Luca's call. Luca (2026-12-30): regenerate it before Task 47,
Task 46b.

**Connectivity without a dump change.** The dumps carry node coordinates
but no connectivity. On the brick, the forest's node and cell order
depends only on the mesh, so a run of the same deck to t = 1e-14 (one
step) gives each node's lattice place and each cell's initial centroid;
`spherical_3d.py` uses it to match cells with their images under the
permutations, to pick the axis and diagonal rows, and to rebuild the
mesh of each symmetry plane. This works only on a brick without AMR:
the eighth sphere's mesh plots (Tasks 49-51) need connectivity in the
dump or another way. The run went to t = 1e-9 at first, on the guess
that the spike's nodes start from rest (moving ~a dt^2 / 2, ~1e-12).
They do not: the nodal solver gives them a velocity of the order of P /
(rho c) in the first step (the origin cell's P 1.3e4 and c 133 at
80^3; measured 6, 18 and 50 at 20, 40 and 80, ~h^-1.5), so at 80^3 the
origin cell's centroid moved 2e-8 (1.3e-6 h) and the script's lattice
check refused it, after the 80^3 run. At t = 1e-14 the nodes move 5e-13
at most (the centroids within 1.3e-11 h of the lattice); the 20 and 40
results are the same to the last digit with either.

**What the node crossing is.** At 20^3, order 2, the mesh on z = 0 (the
script's `--plot`; a zoom near the origin in the scratchpad): the origin
cell, holding the whole energy, has expanded to r ~0.45-0.64, and its far
corner on each axis, node 1, has gone past node 2 (0.6430 against
0.6302 on x). The face of the plane between nodes 1-2 and the next row is
then a bowtie, 16 degrees from the axis; its mirror image about the
plane's diagonal is the second crossed face. The origin cell's corner on
the plane's diagonal (0.451, 0.451) and the next out are the reflex
corners at 45 degrees. These are the thesis's Fig. 3.14b, line for line.
At 40^3 and 80^3 the same cells, nearer the origin (node 1 at 0.54 and
0.45 at order 2): the count of crossed and non-convex faces and of cells
with a non-positive corner volume is the same at 20, 40 and 80.

**The runs.** `spherical_3d.py` on `build/`'s binary frozen to the
scratchpad (this task's source but a comment), `--work` keeping the decks,
dumps and logs there. 20^3 at one thread each, alone (15:30, before the
rest). Then, from 15:35, two chains side by side on this 2-core machine:
80^3 at order 2 at two threads; the 40^3 runs at one thread, Euler,
order 2, order 1 (to 18:05). The full ctest (43 min, `nice`) and the MPI
ranks test for the new decks (~27 min) ran beside them, so the wall
times are high. The 80^3 run ended at 09:45 the next day, the laptop
suspended from 19:22 to 07:09 (42,458 s, from the kernel log): its log's
65,356 s less that is 22,900 s awake, alone after 18:05:

| Run | Threads | Steps | Wall | us per cell-step |
|---|---|---|---|---|
| 20^3, order 1 | 1 | 332 | 22 s | 8.3 |
| 20^3, order 2 | 1 | 340 | 78 s | 28.7 |
| 40^3, order 1 | 1 | 712 | 487 s | 10.7 |
| 40^3, order 2 | 1 | 749 | 1840 s | 38.4 |
| 40^3, order 2, Euler | 1 | 1934 | 6725 s | 54.3 |
| 80^3, order 2 | 2 | 1802 | 22,900 s | 24.8 |

The steps double or a little more with the mesh (332 to 712, 340 to 749
to 1802; 2D's Sedov grows 3.2x per doubling): dt grows 1% a step from the hot origin cell's until
the CFL bound of the expanded flow, so the early steps grow only as the
log of the first dt. Euler mode takes 2.6x the Lagrangian run's steps,
its cells fixed where the gas is hottest.

**MPI ranks test.** "Every forest deck gives the same dump on 1, 2 and 4
ranks" checks that each forest deck of `decks/` is in its list: Task 45's
`kidder_z4_<n>` were not (the MPI build's test would have failed on the
check). Added, at the slabs' cut times (0.0374, 0.0187, 0.00938: the same
dt), with the cube decks cut to ~30 steps (0.0154, 0.00273, 0.000482,
dt ~ h^2.5 from the origin cell). In `build-mpi/`, each new section
passes (20^3 32 s, 40^3 3.0 min, 80^3 21.8 min under load; Kidder 7-58 s),
the list check with them.

## Task 46b — v0.3's cylindrical Sedov oracle regenerated (2026-12-30)

**The file.** `gen_sedov` and `gen_sedov_sphere` share
`sedov_at_own_points`: ExactPack's Sedov at `linspace(0, r_max, 3001)`,
its own evaluation grid, with Task 46's checks (one jump, the density
rising monotonically behind it to within 0.1 of 6, the swept mass
printed). `sedov.json`: shock at 1.000000504, 5.966 at the last point
before it (0.9996), mass inside / (pi r_s^2) - 1 = 1.1e-5.
`sedov_sphere.json` regenerated byte-identical. The old file equals the
new profile (`convergence.oracle_profile`) at every one of its samples
to 9e-16 in density but at r = 1 (2.46 against 5.966): only cells with a
centroid radius in (0.999, 1] move.

**The other oracles**, checked for the same flaw. Sod and LeBlanc are not
evaluated pointwise as the plan guessed: `IGEOS_Solver` interpolates from
a grid of its own, 10001 points plus the region bounds, but it passes the
points asked for to the driver (`prob.driver(x)`), which adds them to
that grid. Every sample of `sod.json` and `leblanc.json` is a grid point
(10206 and 11806 points: 10001 + 201 or 1801 + 4), none between a grid
point and a jump. Noh and Saltzman are closed forms (`np.where`), and
Guderley integrates an ODE per point (`ramsey.state`). `convergence.py
--check-oracles`: Sod 2.2e-13, Noh and Saltzman 0, LeBlanc 1.1e-11. Only
the two Sedov files had the flaw, and the spherical one was made right in
Task 46.

**Re-validation** on a frozen copy of `build/`'s hydro_run (SHA-256
d813ed6c...), `convergence.py --problems sedov --jobs 3` beside
`amr_gate.py --jobs 3 --threads 1`, started 10:22: convergence done at
11:43, the gate at 12:30 (Sedov-AMR 5654, 5952 and 6630 s, Euler the
longest; no suspend). All 6 Sedov convergence dumps byte-identical to
Task 41's (`build/report/dumps`), all 18 gate dumps to Task 42's gate
run: so shock, peak, spread, steps, cell counts, regrids, conservation,
symmetry, the thin slab and the entropy limiter's counts (3 and 5 at 60
and 120, order 2) are the printed ones, no step redone, and the L1 equal
Task 46's measurement: order 1 1.664e-01, 1.161e-01, 5.437e-02, order 2
1.101e-01, 5.027e-02, 1.930e-02, rates 0.52 and 1.09, 1.13 and 1.38.
Sedov-AMR: Ao2 1.9070e-2, 0.988x (bound 1.2x), Adiff 1.9300e-2 (1.000x),
Euler-AMR 1.1003e-1 (5.70x). Both gates pass, no verdict changes.
`SEDOV_UNIFORM_120_L1` is now 1.930e-2; `amr_gate.py --reuse` on the
dumps prints every other line as before.

**The ctest** "cylindrical Sedov at both orders, 30x30" measures L1
0.166418 and 0.110071 (shock and peak unchanged), `convergence.py`'s
values to 15 digits; order 2's expected value 0.1043 is now 0.1101.

**The removed split, re-measured.** The dumps of Tasks 40c and 43 were
still in their sessions' scratch directories (`conv_split`, `gate_split`;
`reval/conv`, `reval/gate`), their decks with `"sp-v-split"`. Against
the old file they give the printed numbers; against the new:

| run | SP-V | split (Task 40c) | split (Task 43) |
|---|---|---|---|
| Sedov 30 / 60 / 120, order 2 | 1.101e-1, 5.027e-2, 1.930e-2 | 6.353e-2, 3.940e-2, 2.261e-2 (+17.2%) | 5.846e-2, 4.003e-2, 2.500e-2 (+29.5%) |
| Sedov-AMR, Ao2 | 1.907e-2 (0.988x) | 2.178e-2 (1.128x) | 2.362e-2 (1.224x) |

The split's L1 fall with the new oracle (120: -4.3%, -5.0%; Sedov-AMR
-3.9%, -5.9%) where SP-V's rise: its cells in (0.999, 1] are denser
(mean 5.54 and 5.74 at 120, SP-V's 4.91), nearer 6 than 2.46. Task 43's
go/no-go (no gated L1 over 5% above SP-V's) and the 1.2x bound are still
missed, Task 40c's stop condition still met: both verdicts stand, with
smaller margins. Annotated in `decisions.md` and `vv_catalog.md`.

**Task 22's two values.** Task 22 listed 1.161e-01 (60, order 1) and
1.101e-01 (30, order 2), since put down to a transcription slip and a
mis-copy; they are the corrected values to the digit. `sedov.json` has one
commit (195068e) and the throwaway script is not in the history, so how is
inferred. On Task 39c's dumps an oracle every 0.001 on [0, 1.2] (the box's
side: ExactPack's grid then has a point at exactly r = 1, behind the shock
at 1.0000005) gives 1.1609e-01 and 1.1007e-01, and 5.4371e-02 at 120, order
1, where Task 22 printed the flawed 5.227e-02; ExactPack called at the
centroids gives 1.1531e-01 at 60, and every 0.005 on [0, 1.7] 1.0496e-01.
So likely a first draft on [0, 1.2], extended to the box's diagonal before
the other runs were measured.

**Figures.** `profiles_sedov_120.png` (`plot_comparison.py`, as
`make_report.py` calls it) and `sedov_amr.png` (`plot_amr.py`) from the
re-validation's dumps; the exact peak just inside the shock goes from 5.92
to 5.97, not visible at their scale. `convergence_v0.3.png` by
`cv.plot` as `make_report.py --expensive` calls it, from Task 41's
`build/report/dumps` for LeBlanc, Kidder and Guderley (every number at its
printed digits, the decks checked equal to the ones `run_one` would write,
nothing run) and the re-validation's Sedov dumps.

## Task 47 — the multi-block forest (2026-12-30)

**How blocks are glued.** A block names its 8 corners; blocks sharing a
side's 4 names (an edge's 2, a corner's 1) are glued there. The forest
turns the names into tree vertices, one per point of each block's tree
lattice, a point on a block's box keyed by what names it in any block
(`VertexKey`: a corner's name; an edge's end names and the distance from
the lower; a side's names from its lowest round to the opposite and the
distances along them), and hands p4est the tree-to-vertex lists
(`p8est_connectivity_complete`). Every block keeps its own lattice; the
lattices lie side by side along x, a tree apart, so a brick's lattice
points are what they were and AMR's lattice arithmetic within a block is
unchanged. A point on a part of a block's box that another block has the
names of is searched for through p4est's point transforms
(`p8est_coordinates_transform_face/_edge/_corner`, which take a point, not
a quadrant: `p8est_quadrant_transform_face` on a node overflows its int32
at a tree's far face, as its own comment says) from every tree reached,
and named by the lowest lattice point found. p4est's edge and corner
transforms list only the trees the faces do not reach, so around the
quarter disc's junction (3 trees, each pair face neighbors) the faces do
it all.

**The brick unchanged.** On `build/`'s final binary (one thread):
`benchmark.py --producer forest --repeat 1 --threads 1`, 7 of 7 dumps
identical (Sod 200 and Noh 200 at both orders, Sedov 60, Kidder 20,
Taylor-Green 80), as on the first working build; the structured
benchmark 8 of 8 (Guderley 50 too; its code is untouched). The AMR decks
cut short (Sedov-AMR to t = 0.1, Sod-AMR to 0.05, Woodward-Colella-AMR to
0.012), Lagrange and Euler (remap order 2), Ao2 and Adiff (T = 0.05): 12
runs, each beside the build before this task (`73f2d85`, frozen to the
scratchpad), every dump byte-identical, on the first working build and
again on the final one; 5 to 220 regrids each (58 to
1520 cells refined), families coarsened in all but Sod Euler-AMR with
Adiff (1 to 1413), preprocessing remaps in every Lagrange run. That covers the regrid's new lookups (canonical points) and
its refined children's corners placed by their offset in the parent.

**Against the brick.** Two cubes of 2^3 trees glued in each of the 24
rotations against the 4 x 2 x 2 brick of [0, 2] x [0, 1]^2: the positions
are exact on these dyadic points, so the meshes are the brick's to the
bit, cell by cell (by centroid), face by face (by center, tags included),
node by node (hanging flags too). The scheme, 30 steps of a smooth state
with outflow, symmetry and pressure sides, both orders: on the uniform
pair (24 rotations) every mass, velocity (over max |V|), total energy and
node position within 2.8e-16 of the brick's; refined across the glued side
(6 rotations), 4.4e-16. A regrid at order 2 on 4^3 trees per cube at level
1, distorted, refining the first cube's cells at the glued side and
coarsening the second's (8 refined, 8 families coarsened, 72 nodes moved),
in 5 rotations: within 1.6e-15, node velocities equal. The bounds the
tests hold, 1e-10 and 1e-12, are the backlog's and SP-V's round-off
margin; the measured values are round-off in the sums' order (a rotated
block takes a node's corners and a cell's nodes in another order).

**Quarter disc.** C (2 x 2 trees), X and Y (3 x 2 each), the arc r = 1:
the junction's nodes 3 cells' corners; the mesh volume the 4 chords'
polygon to 1e-14. At rest, 10 steps at each order, uniform and refined
around the junction (163 cells, levels 0-2): max |V| 5.0e-17 and 1.1e-16,
no node moved. The mirror image is caught by the names (a shared side
going round the same way in both blocks) before p4est sees it: p4est's
own `p8est_connectivity_is_valid` was dropped, as it costs ~n^2 (1.3 s
on a 30^3 brick).

**Cost.** Construction from vertices against `p8est_connectivity_new_brick`
(a timing program linked against the old and new `forest.cpp`, one
thread): 20^3 0.064 s (was 0.016), 40^3 0.69 s (0.14),
`p8est_connectivity_complete` ~linear (0.54 s at 40^3, 2.1 s at 60^3),
80^3 ~6 s expected (not run to the end). `mesh()` within ~5% of the old
(40^3: 2.35 s against 2.24; 20^3 0.26 against 0.25), after asking p4est
for the leaf across only on a block's box (first 8%). Negligible on any
run of these meshes.

## Task 48 — the eighth-sphere and eighth-shell meshes (2026-12-30/31)

**The interrupted first session.** The draft (`layouts.{hpp,cpp}`, the
tests) lost its chat on 2026-12-30 at 16:55: a draft test asked
`refine_trees({1, 19})` to throw out_of_range, but this p4est's
`P8EST_QMAXLEVEL` is 29 (18 is `P8EST_OLD_QMAXLEVEL`, before mid-2020), so
p4est refined two trees to level 19, reached 13 GB, and the OOM killer
took `unit_tests` and the editor's processes with it (the system journal).
`forest::kMaxLevel = 29`, `static_assert`ed against p4est's, replaces the
draft's hard-coded 18; the test asks for 30. New test runs go under a
memory cap since (`ulimit -v`, or a user cgroup for MPI).

**The meshes' tests** (`test_layouts.cpp`, "[layouts]"). Volumes: the
planes exact, the spheres' faces bilinear, so a mesh's volume is the exact
one less what the facets cut off, on each sphere r^3 times a function of
its nodes' directions alone: the eighth sphere's relative deficit 4.21e-3,
1.06e-3, 2.64e-4 at 20, 40, 80 (ratios 3.993, 3.998), equal to the shell's
at n = 4, 8, 16 to 1e-9 (the same equiangular directions; the shell's two
spheres give (r1^3 - r0^3) g). Every node onto a node under the six
permutations, bit for bit, cells and faces and tags with them (20 and 40;
the shell at 2 and 3). 3-cell edges only on the ray x = y = z and, on the
sphere, the cube's 3 edges at its corner (a, a, a), where the cube and two
sectors meet: 22 and 44 at 20 and 40 (the ray's 19 2^k segments and the
edges' 2^k each; the backlog's "only on the ray" misses those). At rest
10 steps at each order, walls and the gas's pressure on the spheres:
speeds at most 1.2e-16, energies and positions unchanged. The GCL by
central differences: 8.0e-13 (63 cells with hanging nodes) and 3.0e-13.
Cells (sector 0, evaluated from the formula): the worst edge ratio 0.425,
in the layer s in [8, 12] (coarse angular cells at its outer side), at
every resolution; the scaled Jacobian 1/sqrt 3 at the cube's corner,
where the junction ray leaves the flat face, in any mapping.

**The deck runs.** `sedov_eighth_20` to t = 1: order 1 363 steps (~5 s),
order 2 359 (~18 s); at 40, 741 and 747 steps (order 2 403 s serial). Mass is the faceted volume (0.900966 at 20 against pi 1.2^3 / 6
= 0.904779, the deficit above); total energy conserved within 8e-15; the
permutation error 9.4e-15 to 3.7e-14, every cell's five images found.

**The mapping: spherical from s = 4 (Luca).** The draft blended straight
lines from the cube's face to the sphere s = 8; its shells bulge along
the diagonal by (1 - mu)(sqrt 3 - 1) a, 31% of the radius at s = 2 and
10.5% at s = 4. Variants of the one constant, built in `build-serial/`
(the source restored after), Sedov to t = 1, L1 = sum |rho - rho(r_c)| V_c
against `sedov_sphere.json` (Task 46's metric), the shock per radial
column of the outer layer (each column's densest cell, by direction at t =
0), axes and diagonal:

| spherical from | L1 o1 20 | o1 40 | o2 20 | o2 40 | axes / diagonal, o2 20 | o2 40 | steps o2 40 | worst edge ratio |
|---|---|---|---|---|---|---|---|---|
| s = 8 (draft) | 0.1071 | 0.0764 | 0.0961 | 0.1027 | 0.998 / 0.986 | 1.010 / 0.984 | 748 | 0.425 |
| s = 4 | 0.1005 | 0.0750 | 0.0888 | 0.0934 | 0.994 / 0.987 | 1.008 / 0.987 | 747 | 0.425 |
| s = 2 | 0.1048 | 0.0718 | 0.0751 | 0.0783 | 0.989 / 0.989 | 1.004 / 0.991 | 1061 | 0.175 |

s = 2's first layer thins to (2 - sqrt 3) a = 0.27 a along the junction,
so its time step drops (1302 steps at order 1, 40). The final build's
`sedov_eighth_20` at order 2 is byte-identical to the s = 4 variant's.

**Sedov at order 2 does not converge from 20 to 40 (for Task 50).** On
every mapping above, order 2's L1 rises from 20 to 40, and at 40 it is
above order 1's: gate item 3 asks for neither. Order 1 converges (rate
0.42-0.55). The error is the shock's anisotropy: at order 2 the axes'
shock runs ahead of r = 1 and the diagonal's behind, smoothly with the
angle (by the column measure the draft's 1.0099, 1.0059, 1.0000, 0.9911,
0.9865 at 0-5, 15-25, 25-35, 35-45, 45-55 degrees from the nearest axis);
L1 by radius puts the growth in [0.9, 1.05]. Looked at:
- *Not the junction or the sectors:* the eighth shell r in [0.6, 1.2]
  (n = 10 and 20, no cube) with a pressure 1 on its inner sphere drives a
  strong shock out into gas at rest (rho = 1, P = 1e-6, to t = 0.3): its
  radius by column 0.9077-0.9080 (n = 10, order 2), 0.9255 in every
  direction to 1e-4 (n = 20, order 2), likewise at order 1. The rhombic
  cells at the junction (120 degrees, forced by the topology) hold a
  radial shock.
- *The inner region imprints early:* the draft's 20 and 40 at order 2
  dumped at t = 0.02 to 0.7, the densest cell within 20 degrees of the
  axes and 15 of the diagonal: the diagonal ahead early, by 12% and 11% of
  the exact radius at t = 0.02 (the blend's bulge where the shock then
  is), behind from t ~0.5 (20) and ~0.15 (40), by 0.5-3% after. A blast's
  shape perturbation swinging through zero, its size set by the
  under-resolved first stage in the cube and blend; at 40 it ends larger.
- *No node crossing at 40* on the axes or the diagonal, any mapping (at
  20, the cube's corner node passes the next on the diagonal at both
  orders, and with s = 4 one more pair at order 1).
Not resolved here: what at order 2 in the inner region (the cube block's
Cartesian cells around the spike, the blend's flat-to-sphere cells) makes
the anisotropy grow with resolution. The cube's Sedov had the axes ahead
too (axis rows 1.005, diagonal 0.996 at 40^3, order 2), shrinking at
80^3. 80 x 256 was not run (Task 50's, ~1.5 h).

**Identity and the brick.** Sedov 20 x 64 at order 2 to t = 1, and 40 x
128 at order 2 to t = 0.05 (206 steps): byte-identical dumps at 1, 2 and
4 threads and from `build-serial/`. Ranks: the three `sedov_eighth` decks
cut to ~30 steps in the MPI build's ranks test, the same dump and log on
1, 2 and 4 ranks. The brick unchanged: `benchmark.py --producer forest
--repeat 1 --threads 2`, 7 of 7 dumps identical to the forest reference.
ctest: 231 of 231 in `build/` and `build-serial/` (9 "[layouts]" cases, 5
new deck cases), 236 of 236 in `build-mpi/`; every ctest and benchmark
under a 10 GB cgroup cap.

**The multi-block reference** (`benchmark.py --producer blocks --repeat 3
--threads 1 --write-reference`, `tests/reference_dumps/blocks/
hashes.json`, written once): Sedov on the eighth sphere at 20 x 64,
order 1 (363 steps, 5.5 s) and order 2 (359, 22.7 s), and 40 x 128 at
order 2 (747, 397 s, 50 MB); each deck's three repeats identical, each
hash that of the s = 4 variant's run from `build-serial/`. The eighth
shell has no deck yet (Kidder's profile on it is Task 49's), so none of
its runs is in the reference.

## Task 49 — Kidder on the eighth shell (2026-12-31)

The results against gate item 2 are in `vv_catalog.md`, "Kidder on the
eighth shell": not met, order 2's entropy error 0.0167, 0.0349, 0.1504 at
10, 20, 40. Here, what else was measured. Dumps and logs in
`build/kidder_shell/` (git-ignored), one frozen `hydro_run` for all.

**Costs** at 4 threads: order 1 23 s, 161 s, 3218 s at 10, 20, 40; order 2
52 s, 709 s, 14323 s (the 20 with other work on the machine). The whole
family ~5.1 h, not the ~3.5 h planned.

**The jet along the junction**, r / (h r_0) - 1 of the nodes on x = y = z
at tau_1. Order 2 at 40: -7e-4 at the inner sphere, below 1e-3 in size
over the inner 23 of 40 layers, then growing smoothly outward, 1.2e-2 at
node 32 (of 0 to 40), 4.1e-2 at 36, 0.126 at 40. Order 1 at 40: -4.2e-3 to
-2.2e-3, no jet. The largest entropy error per layer follows it: ~1e-4
over most of the inner half, 1e-2 passed in the outer 6 layers, 0.150 in
the last.

**Without the limiter** (order 2, `kidder_shell_{10,20}_onone`): the outer
junction node +4.35% and +6.89% against SP-V's +4.3% and +6.6%, entropy
0.0166 and 0.0379 against 0.0167 and 0.0349. So the limiter neither
causes nor holds the jet at 10 and 20. Not run at 40.

**tau_2** (4 threads): order 1 26 s and 440 s at 10 and 20; order 2
stopped after 88 s and 2341 s, "nodal solver: Newton did not converge in
50 iterations" at second order and in the first-order redo, one step after
a first such failure whose redo passed. dt had fallen to 4.5e-6 at 20 by t
= 0.2441. Where on the mesh it fails was not looked at.

**Symmetry:** the permutation error is 2.9e-14 to 2.6e-13 at order 1,
4.9e-14 to 1.8e-12 at order 2: the jet is the same in the three blocks,
not round-off growing.

**Identity.** 10 to t = 0.0477 and 20 to t = 0.0100 at both orders:
byte-identical dumps at 1, 2 and 4 threads and from `build-serial/`; the
three decks cut short in the MPI build's ranks test, the same on 1, 2 and
4 ranks. ctest 235 of 235 in `build/` and `build-serial/`, 240 of 240 in
`build-mpi/`. `benchmark.py --repeat 1 --threads 4`: 7 of 7 dumps
identical to the forest reference, 3 of 3 to the multi-block one. That reference is written
once (Task 48), so the shell is not in it.

## Task 49b — Why order 2 loses to order 1 on the eighth sphere (2026-12-31)

Steps 1-3 of the plan (`backlog.md`). No source changed: the switches below
were throwaway builds, kept as patches with their decks, logs and measuring
scripts in `build/sedov_eighth/diag/` (git-ignored); the uniform family's
dumps, from the unmodified build and the plain decks, in
`build/sedov_eighth/`, for Task 50. With the switches off the build gives
the reference hash of 20 x 64 at order 2; the family's 40 x 128 at order 2
gives its own.

**80 x 256.** L1 = sum |rho - rho(r_c)| V_c, as in Task 48. "Gap": the
radius where the density falls through 2.5 ahead of its peak, interpolated
between the mean cells of layers of equal initial radius, within 8 degrees
of an axis less within 8 degrees of the diagonal, over the exact shock
radius (positive: the axes ahead). It is not Task 48's densest-cell measure.

| | L1 o1 | L1 o2 | gap o1 | gap o2 | steps o1 / o2 |
|---|---|---|---|---|---|
| 20 x 64 | 0.1005 | 0.0888 | -0.0014 | +0.0118 | 363 / 359 |
| 40 x 128 | 0.0750 | 0.0934 | +0.0080 | +0.0172 | 741 / 747 |
| 80 x 256 | 0.0467 | 0.0588 | +0.0072 | +0.0113 | 1704 / 1811 |

So the gap shrinks from 40 to 80 and order 2 converges there (rate 0.67,
order 1 0.68), but its L1 stays 26% above order 1's: gate item 3 fails at 40
and at 80. Densest cell at 80: 0.9970 (order 1), 1.0027 (order 2), inside
the item's 0.05. Permutation error 6.0e-14 and 3.8e-13. Order 2's excess at
80 is ahead of r = 1 (0.0283 of L1 in [1, 1.05), order 1 0.0167). Wall time
3426 s at 1 thread and 8659 s at 2, with other runs on the machine.

**When.** The gap against the shock radius R, 40 x 128 (nan: no crossing in
a cone, the shock still inside too few layers):

| R | 0.30 | 0.40 | 0.50 | 0.60 | 0.70 | 0.80 | 0.90 | 1.00 |
|---|---|---|---|---|---|---|---|---|
| order 1 | -0.055 | -0.029 | -0.008 | -0.000 | +0.005 | +0.006 | +0.008 | +0.008 |
| order 2 | -0.046 | +0.001 | +0.029 | +0.023 | +0.022 | +0.028 | +0.019 | +0.017 |

Both orders leave the inner region with the same dent, the diagonal ahead by
~5% at R = 0.3. At order 1 it dies nearly monotonically; at order 2 it
swings through zero and overshoots, the axes ahead. At 20 x 64 likewise,
later: order 2 -0.058 at 0.3, zero near 0.7, +0.012 at 1.

**Where.** Order 1 (chi_P = chi_V = 0) in the cells whose initial centroid
is within r_1, order 2 outside:

| r_1 | L1 20 | gap 20 | L1 40 | gap 40 |
|---|---|---|---|---|
| none (order 2) | 0.0888 | +0.0118 | 0.0934 | +0.0172 |
| 0.06 (the cube) | 0.0888 | +0.0118 | - | - |
| 0.12 | 0.0795 | +0.0082 | - | - |
| 0.24 (cube and blend) | 0.0752 | +0.0074 | 0.0757 | +0.0170 |
| 0.48 | 0.0977 | +0.0004 | **0.0530** | +0.0078 |
| all (order 1) | 0.1005 | -0.0014 | 0.0750 | +0.0080 |

(0.06 changes nothing at 20: the limiter already gives the spike's one cell
chi = 0.) With the first half of the radius at order 1, order 2 outside is
29% below order 1 at 40: the loss is made inside r ~0.5, not where the shock
ends. Not a fix, a diagnosis: r_1 is a radius of this problem.

**Not the propagation.** The same meshes started from the exact profile at R
= 0.42 (outside the blend; the oracle scaled, averaged radially over each
cell): at order 2 the gap at 40 x 128 is within 7e-4 from R = 0.6 to 1, and
at 20 x 64 it is 9e-4 at R = 1 (up to 6.5e-3 on the way). With a dent put in
(the axes 3.3% ahead, the cubic harmonic, 20 x 64) it falls to 0.9% at order
1 and 0.8% at order 2. Only the roundness is read from these: the sampled
start puts the shock 2-5% ahead, so their L1 says nothing, and that order 2
beats order 1 from a round start was not shown.

**Not the limiter.** `"limiter": "none"`: L1 0.1335 and 0.0981, gap +0.0052
and +0.0111 at 20 and 40; above order 1's L1 at both.

**Conclusion.** The point spike's first stage, a few cells across, leaves a
dented blast at both orders; order 1's dissipation removes the dent, order 2
keeps it and it overshoots. Which part of that stage makes the dent (the
cube-shaped spike cell, the Cartesian cells, the blend) was not separated.

**A defect found on the way: SP-V at a symmetry wall.** `velocity_limiters`
takes its controls from the real cells of C(P(c)) only (`decisions.md`,
"Limiter: SP-V", "no ghost cells": our choice). A mirrored pressure is the
same number, a mirrored velocity is not, so a wall cell is limited more than
the same cell of the full domain. Sedov on the octant [0, 0.6]^3 (8^3)
against the full cube [-0.6, 0.6]^3 (16^3, 8 E) to t = 0.1, the largest
relative density difference: order 1 4.4e-12, order 2 **2.4e-2**, order 2
with the mirror images among the controls (each c' of C(P(c)) across each
set of walls holding a node shared by c and c', as the remap's stencil)
1.4e-13. It does not cause the finding above: with the images the eighth
sphere's L1 is 0.0928 and 0.1006 at 20 and 40, gap +0.0125 and +0.0180. On
the 2D problems, order 2 (the switch knows only walls at coordinate 0, so
not the channels of Sod and Saltzman):

| | SP-V | with the images |
|---|---|---|
| Noh 50 / 100 | 3.098e-2 / 1.562e-2 | 2.129e-2 / 1.077e-2 |
| Sedov 30 / 60 | 1.101e-1 / 5.027e-2 | 7.526e-2 / **5.934e-2** |
| Kidder 10 / 20 | 2.836e-3 / 8.276e-4 | the same |
| Guderley 50, at 0.6 / 0.9 | 8.511e-2 / 1.209e-1 | the same; spread at 0.9 3.15 to 0.00 |

Not adopted here: it changes published numbers, Sedov 60 for the worse, and
is not this task's cure. Its own task,
before Task 50 (Luca, 2026-12-31: Task 49d).

## Task 49d — SP-V's mirror images at symmetry walls (2027-01-01)

The rule is in `decisions.md`, "Limiter: SP-V", *Mirror images*. The wall
code of the remap's stencils moved to `src/bc/walls.{hpp,cpp}`, shared by
both; the limiter takes Symmetry walls only, found once per `StepTopology`
(start and regrid). Every run below from one frozen binary; its dumps, logs
and scripts are in `build/reval49d/` (git-ignored).

**What must not change does not** (old and new binary, short runs): order 1,
unlimited order 2, and order 2 with no Symmetry wall are bit-identical. At
order 2 with walls but 1D or radial flow along them (Sod, Kidder) the change
is round-off, 1e-13 at most. The octant equals the full cube to 1.4e-13 in
density; order-2 dumps are the same on 1, 2 and 4 ranks.

**Re-validation.** `convergence.py`: passes at both orders, every order-1
number unchanged. `amr_gate.py`, both modes: one failure, Sedov-AMR's L1
2.974e-2, 1.541x the old uniform 120 (bound 1.2x). Kidder on 4 layers
passes; the eighth shell at 10 and 20 as in Task 49 (still failing on its
entropy, Task 49c). Order 2, L1:

| | before | with the images |
|---|---|---|
| Noh 50 / 100 / 200 | 3.098e-2, 1.562e-2, 7.914e-3 | 2.129e-2, 1.077e-2, 5.500e-3 |
| Saltzman 50 / 100 / 200 | 7.041e-2, 3.104e-2, 1.557e-2 | 6.940e-2, 3.106e-2, 1.559e-2 |
| Sedov 30 / 60 / 120 | 1.101e-1, 5.027e-2, 1.930e-2 | 7.526e-2, **5.934e-2, 3.050e-2** |
| Sedov-AMR, Ao2 | 1.907e-2 | **2.974e-2** |
| Woodward-Colella 125 / Ao2 | 7.848e-2, 8.598e-3 | 8.658e-2, 9.176e-3 (new reference) |
| Woodward-Colella Euler-AMR, Ao2 | 9.711e-2 | 9.307e-2 |
| Eighth sphere 20 x 64 | 0.0888 | 0.0928 |
| Sod, LeBlanc, Kidder, Guderley | | the same digits |
| Guderley 50 / 100 at 0.9, ring spread | 2.3-3.2 | 1.1e-11, 6.1e-8 |

**Why Sedov 60 and 120 get worse.** A throwaway build chose the cells and
the times that get images. Sedov 30:

| images | L1 |
|---|---|
| none | 1.1006e-1 |
| everywhere | 7.5263e-2 |
| the origin cell only | 7.5263e-2 |
| everywhere but the origin cell | 1.1006e-1 |
| everywhere, t < 0.01 / t < 0.05 / t > 0.05 | 1.0966e-1 / 7.8856e-2 / 7.3911e-2 |
| none, on the full plane [-1.2, 1.2]^2 | 7.5263e-2 |

So it is one cell, and the old quarter-plane number was not the full
plane's. At 120 the extra error is a shift of the shock outward by
0.06-0.22% at every angle. From a resolved start (the exact profile at R =
0.32, core density floored at 0.01; Sedov 30) images or none differ by 0.02%
in L1; the L1 itself is not meaningful, the sampled start having 20% too
much energy.

Is the one-cell source the cause of the overshoot? No. Size 30's source (a
0.04 square) on finer meshes, to t = 0.1, order 2, R_eff / sqrt(t) (the
blast radius from the second moment of mass, 1 for the exact point blast):

| cells across the source | no images | images |
|---|---|---|
| 1 | 0.9826 | 1.0008 |
| 2 | 1.0018 | 1.0066 |
| 4 | 1.0025 | 1.0031 |
| 8 | 1.0005 | 1.0006 |

Both tend to ~1.0005, so the overshoot is order 2's own error on a coarse
blast. With one cell across, as the decks start, no images means 1.8% too
slow early on, and that hid part of the later overshoot: at t = 1 R_eff is
1.0018, 1.0033, 1.0028 at 30, 60, 120 without them, 1.0083, 1.0058, 1.0037
with them. Why order 2 overshoots there was not traced.

**Decided by Luca (2027-01-01):** the images stay, and `amr_gate.py`'s
comparator is re-measured with the same limiter, 1.930e-2 to 3.050e-2. The
gate then passes on these dumps, Sedov-AMR at 0.975x.

**Sedov on the cube** (order 2, not gated, re-run after that decision): L1
1.259e-1 to 1.495e-1 at 20^3 and 9.327e-2 to 1.013e-1 at 40^3. Order 1 has
1.383e-1 and 1.016e-1, so order 2 no longer beats it at 20 and is level at
40. 80^3 and the Euler run were not re-run. For Task 50: the eighth sphere
was already above order 1 at 40 and 80 before the images, which add 4% and
8% at 20 and 40.

**Reference hashes** (`benchmark.py`, one thread, nothing written): order 1
and Taylor-Green (unlimited) identical for every producer. The 11 order-2
SP-V decks, all with symmetry walls, differ (16 dumps):

| producer | differ | largest relative density difference |
|---|---|---|
| structured | sod_200, kidder_20, guderley_50 (t = 0.1 to 0.6, 6 dumps) | round-off (Sod 6.6e-13, Kidder 4.1e-13, Guderley 3.5e-14 at 0.4) |
| structured | noh_200, sedov_60 | real |
| forest | sod_200, kidder_20 | round-off |
| forest | noh_200, sedov_60 | real |
| blocks | sedov_eighth_20, sedov_eighth_40 | real |

(Sizes from the kept convergence dumps, old against new.) Rewritten by
Luca's decision (2027-01-01): the hashes and step counts of these 11 decks
only, each file's `rehashed` entry names them; the timings stay the original
builds', `benchmark.py`'s speed baseline.

## Task 49c — The jet at the shell's junction (2027-01-01/02)

No source changed. The switches were a throwaway build; patches, scripts,
decks, logs and dumps in `build/kidder_shell/diag/` (git-ignored). Order 2
at 10 unless said; "none" is without the limiter, whose jet is the same.

**The flow itself is unstable at the outer face.** With xi = x / h and ds =
dt / (t_foc h^2), gamma = 5/3 makes Kidder's equations autonomous, and a
displacement grad(r^l Y_l) is an exact linear mode that grows as cosh(sqrt(l)
s): Rayleigh-Taylor, the shell pushed inward by a massless pressure. The
modes r^-(l+1), largest at the inner face, oscillate. tau_1 is s = 1.317. (The
thesis, p. 79, cites this growth, its ref. [93].) Measured, l-mode Re (x +
iy)^l of amplitude 1e-5 on the whole mesh, growth at tau_1:

| l | exact | order 2 | order 1 |
|---|---|---|---|
| 4 | 7.00 | 7.01 | 6.17 |
| 8 | 20.75 | 21.17 | 12.12 |
| 16 | 97.0 | 89.4 | 13.5 |

So order 2 is right to amplify, and order 1 has no jet by tau_1 because it
damps.

**Gain of one outer node** moved out by 1e-5, at tau_1:

| | on the junction | in a sector's middle |
|---|---|---|
| order 1, 10 | 1.40 | 1.29 |
| order 2, 10 | 27.6 | 16.2 |
| order 2, 20 | 58.4 | 22.9 |

A regular node amplifies too; the junction's more (not explained).

**The seed is the truncation error.** At every stage the scheme's error on
the exact state (the initial mesh scaled by h) was subtracted, limiter none:

| subtracted | outer junction node, r / (h r_0) - 1 | outer face, rms |
|---|---|---|
| nowhere | +4.35e-2 | 3.0e-3 |
| everywhere | -1.9e-5 | 2.7e-8 |
| in the line's cells and their nodes only | +8.2e-2 | 5.5e-3 |
| everywhere but there | -2.7e-2 | 2.1e-3 |

With no truncation error there is no jet: the scheme has no instability of
its own on this mesh. Correcting the line's cells alone makes it worse: what
seeds the jet is the difference between the error there and around it. At t =
0 that difference in the outermost layer's acceleration (SP-V) is -2.6e-3,
-1.2e-3, -5.7e-4 of the exact one at 10, 20, 40: order h.

**Why it grows with resolution.** The seed falls algebraically, the finest
wavelength's growth rises exponentially. The jet from 10 to 20: 1.67e-3 to
1.09e-3 at s = 0.6, 1.05e-2 to 1.02e-2 at s = 1, 4.3e-2 to 6.6e-2 at tau_1.
Only the trend is explained: gain (x 2.1) times the t = 0 seed (x 0.46) would
give a level jet at tau_1, not x 1.5 (the error also seeds during the run).
40 was not re-run.

**Not the gradients.** SP-V's velocity gradient is wrong by O(1) at the
pressure faces (its radial part 0.64 of the exact one, 0.51 at the junction, at
s = 0.5, 10; no better at 20, s = 0.1). But:
- a least-squares gradient (exact on linear fields) leaves the jet at s = 1
  unchanged, 1.05e-2;
- the exact velocity gradient cuts it from 4.3e-2 to 0.68e-2 at tau_1, but only by
  damping: mode l = 16 then grows 8.9 by s = 1, not 27.3. Not a cure;
- the exact pressure gradient leaves it (5.1e-2); gradients iterated on the
  second-order solution make it far worse (0.45).

**How far it reaches** (Task 49's dumps, order 2, largest |P / rho^gamma - 1|
at tau_1 over the cells at least this far from x = y = z at t = 0):

| | all | 5 deg (98% of the mass) | 10 deg (94%) | 20 deg (76%) |
|---|---|---|---|---|
| 10 | 0.0167 | 0.0167 | 0.0125 | 0.0112 |
| 20 | 0.0349 | 0.0150 | 0.0058 | 0.0055 |
| 40 | 0.1504 | 0.0090 | 0.0051 | 0.0030 |

## Task 49e — Why order 2 overshoots on a point blast (2027-01-02)

No source changed. Throwaway build, scripts, histories and outputs in
`build/sedov_blast/diag/` (git-ignored); with its switches off it gives Sedov
30's order-2 dump byte for byte.

**Answer.** The overshoot is the O(h) offset of a captured shock in a
decaying blast, not a defect found in the order-2 step, and not special to
the start: it is made as the shock travels. In 2D order 1 has it too, but its
dissipation *behind* the shock holds the blast back by about as much, so its
radius looks better than it is. Order 2 removes that dissipation and the
offset shows.

**The radius error split.** I = sum m r^2 obeys I'' = 4 K + 4 sum P V in 2D, so
the error of R_eff (Task 49d's measure) is a sum of three parts: cells moving
faster than their V_c, the nodal forces against the cells' P, and the
energy split. In % of R at t = 1:

| | velocity | force | energy | total |
|---|---|---|---|---|
| 30, order 1 | +1.16 | -0.30 | -0.69 | +0.17 |
| 30, order 2 | +0.93 | +0.31 | -0.40 | +0.84 |
| 60, order 1 | +0.58 | -0.11 | -0.27 | +0.20 |
| 60, order 2 | +0.48 | +0.24 | -0.13 | +0.59 |

K / E is *below* the exact 0.2086 at both orders. The velocity part is made in
the cells the shock crosses, not at the source; a steady planar shock (a
piston) has it too, 0.33 h at order 1 and 0.23 h at order 2, and there the
cells still end within 0.07 h of the exact position. So the parts are not
errors one by one; only their sum is.

**It scales with h.** Order 2's total over h falls on one curve of R / h, over
three meshes and three times (0.1, 0.3, 1):

| R / h | 8 | 14 | 16 | 25 | 27 | 50 | 100 |
|---|---|---|---|---|---|---|---|
| error / h | 0.01 | 0.11 | 0.14 | 0.21 | 0.23 | 0.29 | 0.37 |

So in % of R it falls, a little slower than h. The measure's own error on the
exact flow is within 0.08% at t = 1.

**The switches.** A planar blast in one row of cells (no angles), 120 cells;
position error over h at t = 0.1 / 0.3 / 1:

| | |
|---|---|
| order 1 | -1.06 / -1.24 / -1.16 |
| order 2 | -0.17 / +0.05 / +0.33 |
| P at first order | -0.18 / +0.02 / +0.33 |
| V at first order | -1.15 / -1.29 / -1.18 |
| V at first order where div V < 0 (the shock) | -0.09 / +0.15 / +0.48 |
| V at first order elsewhere (behind it) | -1.23 / -1.38 / -1.32 |
| chi_V x 0.75 / 0.5 / 0.25, at t = 1 | +0.04 / -0.31 / -0.71 |
| unlimited | -0.43 / -0.32 / -0.18 |
| CFL and volume fraction halved | as order 2, within 0.001 |

Sedov 30 agrees, R_eff - 1 and L1 at t = 1: order 2 +0.84%, 0.0752; V at first
order at the shock +1.14%, 0.0942; behind it -0.27%, 0.1871; everywhere
+0.01%, 0.1596. On the fixed source to t = 0.1 (1 and 2 cells across), forward
Euler, half the CFL, the near-rest threshold (1e-5 to 0.3) and the entropy
limiter change the radius by less than 0.15%. So V's reconstruction behind
the shock is what separates the orders, and every switch that lowers the
overshoot there adds order 1's damping: V at first order more than doubles
Sedov 30's L1. None is a cure.

**An independent scheme does it too.** Von Neumann-Richtmyer in 1D (staggered,
quadratic viscosity, one-cell source, written for this) overshoots more:
about 1.0 h in cylindrical and in spherical symmetry, nearly constant from
R / h = 10 to 70. In planar symmetry it goes from 0.40 to 1.00 h at 120, gaining
~0.25 h per doubling of R / h, as order 2 does (~0.24). Its offset follows the shock's
thickness: the viscosity x 4 doubles it (0.71 to 1.44 h, cylindrical, 60). It is
not energy conservative, but gains only 0.2-0.7%, worth 0.04-0.17% of R against
an offset above 1%, and least where the offset is largest.

**The cube** (20^3, same split with I'' = 4 K + 6 sum P V, R_eff - 1 at t = 1):
order 1 +1.74%, order 2 +1.71% (0.29 h), V at first order +1.40%, at the
shock only +2.07%, behind it only +1.03%, P at first order +2.07%. The same
offset, and the same effect of V behind the shock. But order 1 overshoots as
much here (P at first order pushes out, V at first order holds back), so the
radius does not explain why order 2's L1 is above order 1's at 20 (1.495e-1
against 1.383e-1); that stays open. 40^3 and the eighth sphere were not run.

**What is left.** A thinner captured shock or a finer mesh at it (AMR) is what
reduces the offset. Why unlimited order 2 ends behind, not ahead, was not
traced.

## Task 49f — Why order 2's L1 is above order 1's on the Sedov cube at 20 (2027-01-02)

No source changed. Scripts, the throwaway build and the dumps at t = 1 in
`build/sedov_cube49f/` (git-ignored); with its switches off the build gives
both orders' 20^3 dumps byte for byte.

**Answer.** Order 2's front is further out than order 1's, and the L1 at a
shock charges for that more than for order 1's smearing. Measured against the
exact profile moved to where the front is, order 2 is far better. No defect
found.

L1 at t = 1, and the lowest L1 against the exact profile with its shock at
R (1 + a), for one a over all directions (a in steps of 0.1%); then the best a
on its own for the cells nearest (at t = 0) an axis, a face diagonal and the
cube's diagonal. Not a corrected L1: the mass is not rescaled.

| | L1 | best a | L1 there | a: axis / face / diagonal |
|---|---|---|---|---|
| cube 20, order 1 | 0.1383 | +0.3% | 0.1357 | +0.5 / +0.1 / -0.1 |
| cube 20, order 2 | 0.1495 | +0.8% | **0.0880** | +0.8 / +0.9 / +1.0 |
| cube 20, order 2, no images | 0.1259 | +0.7% | 0.0876 | +0.5 / +0.7 / +0.8 |
| cube 40, order 1 | 0.1016 | +0.2% | 0.1000 | +0.8 / +0.1 / -0.4 |
| cube 40, order 2 | 0.1013 | +0.6% | **0.0516** | +0.9 / +0.6 / +0.4 |
| eighth sphere 20, order 1 | 0.1005 | -0.2% | 0.0997 | -0.3 / -0.1 / +0.0 |
| eighth sphere 20, order 2 | 0.0928 | +0.4% | 0.0781 | +0.6 / +0.4 / +0.2 |
| eighth sphere 40, order 1 | 0.0750 | +0.1% | 0.0749 | +0.3 / +0.0 / -0.5 |
| eighth sphere 40, order 2 | 0.1006 | +0.8% | 0.0662 | +1.3 / +0.5 / +0.1 |

- *Where the excess is* (cube 20): at the shock. Order 2 has 0.0748 of its
  L1 in r [1, 1.05) against 0.0610, and 0.0158 in [0.90, 0.95) against
  0.0059: too dense ahead, too light behind. Ahead of 1.05 order 1, smeared,
  is the worse one (0.0128 against 0.0034).
- *Not the dent of Task 49b* on the cube at 20: order 2's front is out by the
  same 0.8-1.0% in every direction. On the eighth sphere at 40 the dent is
  there too (1.3% on the axes, 0.1% on the diagonal), and allowing a its own
  value per direction takes order 2 on to 0.0491 (order 1 to 0.0686).
- *The images of Task 49d* change where the front is, not the profile: without
  them the displaced L1 is the same (0.0876 against 0.0880). They let the
  blast start sooner, as in 2D, and it is again the origin cell: without
  images there only, the same digits as without any.
- *Not the phase* of the shock in the cells: both offsets hold through the
  run. L1 / R^3, and a from the fit below:

| R | 0.43 | 0.59 | 0.68 | 0.78 | 0.88 | 1.00 |
|---|---|---|---|---|---|---|
| order 1 | 0.286, +0.2% | 0.205, +0.4% | 0.181, +0.4% | 0.160, +0.4% | 0.146, +0.4% | 0.138, +0.4% |
| order 2 | 0.246, +1.2% | 0.197, +1.3% | 0.179, +1.2% | 0.165, +1.1% | 0.155, +1.0% | 0.149, +1.0% |

  Order 2 is the lower one until R ~0.7 (12 cells), then order 1.

**A check without the code's output.** The exact profile smeared by a Gaussian
of width w (mass conserved) and displaced by a, L1 against the exact one:

| w | a = 0 | 0.4% | 0.8% | 1.0% |
|---|---|---|---|---|
| 0 | 0 | 0.0604 | 0.1157 | 0.1416 |
| 0.01 | 0.0642 | 0.0858 | 0.1226 | 0.1425 |
| 0.02 | 0.1218 | 0.1233 | 0.1508 | 0.1655 |

A thin shock pays for every displacement, a smeared one hardly for the first
0.4%. But at the same a, up to the 1% met here, the thinner one is still the
lower, so a sharper peak alone does not explain the order: the difference in
a is needed. Fitted to the
runs at cube 20: order 1 a = +0.4%, w = 0.018; order 2 a = +1.0%, w = 0.010;
this model's L1 is then 0.116 and 0.143, the right order, 16% and 5% below
the runs'.

**With Task 49e's equal radii** (both 1.7% out): that radius is a second moment
of mass. Order 1 reaches it with a front less far out plus gas pushed ahead
of the shock by the smearing, order 2 with the front itself. So "not the
radius" held for the moment, not for the front.

**What it means for Tasks 50 and 51.** The front's offset is Task 49e's, a
captured shock's. At 40 on the cube it is still 0.6% (0.13 cells at 20, 0.20 at
40), so at these sizes order 2's L1 may stay level with or above order 1's.
80^3 was not re-run with the images. A switch that moves the front back by
adding damping would lower this L1 and worsen the profile (Task 49e).
