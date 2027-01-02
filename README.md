# HYDRO

A 3D-native, cell-centred Lagrangian hydrodynamics code in C++17, following
the EUCCLHYD-type scheme of Colaïtis, Guisset & Breil, *"A cell-centered
AMR-ALE framework for 3D multi-material hydrodynamics, Part I"* (SSRN
preprint 5167115).

The aim is a verified hydro operator, checked against exact solutions at
several resolutions, that can run CINDER's canonical 150 µg DT point design
as a 2D cylindrical hydro-only problem. That run tests whether the resolved
trajectory departs from CINDER's 0D assumption in the way CINDER's own
qualification report predicts. This is a personal project, not a First Light
Fusion deliverable.

## Status

**v0.1 done** (first-order Lagrangian hydro, no AMR): Sod, planar Noh and
the Saltzman piston, run through the `hydro_run` driver, match their exact
solutions at one resolution. **v0.2 done** (second-order extension, paper
Sec. 2.3, selectable per deck): Sod, Noh and Saltzman at 3 resolutions have
second-order errors below first-order ones at every resolution, and the
Taylor-Green vortex converges at order ~2
([docs/vv_catalog.md](docs/vv_catalog.md)). **v0.3's gate is met**
(Task 25): LeBlanc, cylindrical Sedov, Kidder and Guderley converge at both
orders, second order below first at every resolution, every per-problem
bound met. The gate's wording is still marked proposed in
[docs/roadmap.md](docs/roadmap.md) until Luca agrees it. **v0.3.5's gate
is met** (Task 30; performance on one machine): every dump bit-identical
to the pre-v0.3.5 build serially and at 1, 2 and 4 threads, the V&V
report's tables and figures unchanged, Sedov 120 at order 2 in 19.5 min
at 4 threads (4.6x; the ~15 min target missed, why in the roadmap).
Baseline recorded in Task 26; `scripts/benchmark.py` times a fixed deck set and checks every
dump bit-identical to the pre-v0.3.5 build. The Newton loop of the nodal
solver is 1.3-1.7x faster serially, every dump bit-identical (Task 27);
memory per cell is down 22% and no longer grows with the step count on
large meshes, the benchmark 1.5-1.9x faster than before v0.3.5 (Task 28).
OpenMP threads (Task 29): every dump still bit-identical at 1, 2 and 4
threads and from the build without OpenMP; 2 threads (this machine's 2
cores) run the benchmark 1.7-1.9x faster than serially, 2.3-3.4x faster
than before v0.3.5. Thread count from `OMP_NUM_THREADS`; build without
threads with `-DHYDRO_OPENMP=OFF`. `make_report.py --expensive` then took
1 h 16 min (was ~2.5 h). **v0.4's gate is met** (Task 41; AMR on the
p4est forest, Lagrange and indirect Euler, MPI): Sod-AMR's L1 1.035x the
uniform 200 x 4 x 4's with at most 736 of its 3200 cells (Euler-AMR
1.091x the uniform Euler run's, 925 cells), Woodward-Colella-AMR 0.106x
the uniform 125's (Euler-AMR 0.379x), Sedov-AMR 0.975x v0.3's uniform
120 (values of Task 49d, which put mirror images at symmetry walls into
the velocity limiter); mass, momentum and
energy conserved across every regrid to ~1e-14; v0.3's tables unchanged
with its decks on the forest; every dump
bit-identical at 1, 2 and 4 threads, without OpenMP and on 1, 2 and 4 MPI
ranks. Sod-AMR stays 1D to round-off, and Woodward-Colella Euler-AMR too
since Task 42's remap fix; on Sedov and on Woodward-Colella-AMR in
Lagrange mode that check is reported, not gated (Sedov's: Tasks 40c and 43).
**v0.5** (genuinely 3D problems; gate agreed in Task 44): item 1, Kidder
on 4 z layers equal to its slab, is met (Task 45); item 6, Sedov on the
cube, is reported (Task 46). The multi-block forest the eighth sphere
needs is in (Task 47), every brick forest dump unchanged, and so are the
eighth sphere's and eighth shell's meshes and decks (Task 48). Found on
the way, for item 3: Sedov on the eighth sphere at order 2 does not yet
converge from 20 x 64 to 40 x 128, and at 40 its L1 is above order 1's
([NOTES](docs/NOTES.md), "Task 48"). Item 2, Kidder on the eighth shell,
is met (Tasks 49 and 49c) with its entropy bound of 0.01 gated at least 10
degrees from the line where the three blocks meet (0.0051 at 40 cells). On
that line order 2 throws a jet that grows with resolution, 0.150 over all
cells: the flow's own instability seeded by the mesh, reported
([NOTES](docs/NOTES.md), "Task 49c").

- Milestones and Definition of Done: [docs/roadmap.md](docs/roadmap.md)
- Task-level progress and what's next: [docs/backlog.md](docs/backlog.md)

## What it does today

- Ideal-gas EOS
- Polyhedral mesh stored flat with offsets (CSR; Task 32), ready for the
  hanging nodes of AMR, produced today by a structured hexahedral
  generator (`nz = 1` is the "2D" thin-slab mode), with nodal face-area
  vectors (paper Eq. 5) for faces of any node count
- Saltzman's skewed mesh as an optional perturbation of the structured mesh
- Polar mapping of the structured mesh (`"mesh": {"mapping": "polar"}`):
  x is the radius, y the angle in degrees, for quarter shells and quarter
  discs. Down to r = 0 the axis is one node per level and the cells there
  are triangular prisms; walls on the two radial planes pin it
- Boundary conditions on the nodal solver: symmetry/reflecting walls,
  outflow, pistons (walls moving with a prescribed velocity), and a
  prescribed pressure, constant or Kidder's time law, evaluated at each
  stage's time
- First-order Lagrangian step (paper Eqs. 1–4): nodal solver, corner forces,
  cell and node updates. It conserves mass, energy and volume to round-off
  in a closed box, and Sod on a 100×2×2 slab matches the exact solution
  (L1 density error 0.020) with a fixed timestep
- Two-shock (Dukowicz) impedance in the nodal solver instead of the paper's
  acoustic one, so cold gases work: planar Noh on 100 cells gives the
  post-shock plateau within 0.2% and converges at first order (see
  [docs/decisions.md](docs/decisions.md))
- Timestep controller: acoustic CFL, relative volume change (which bounds
  dt in a cold gas), growth limit and `dt_max`
- `hydro_run <deck.json> [dump.json]`: runs a JSON deck (mesh, ideal gas,
  boundaries, initial regions or a radial profile from a table, time
  control) and writes the final state as JSON, plus intermediate dumps at
  the deck's `output.dumps` times. `decks/sod.json` gives L1 density error 0.0195 against the exact
  solution in 211 steps, `decks/noh.json` 0.0194 in 856 steps, and
  `decks/saltzman.json` 0.0454 in 1052 steps. `scripts/plot_comparison.py` plots a dump against
  the exact solution. `--probe cell_id` and `--probe-node node_id` trace
  cells and nodes step by step as JSON lines. Formats:
  [docs/deck_format.md](docs/deck_format.md)
- Second-order scheme, selected with `"scheme": {"order": 2}` in a deck
  (experimental, first order stays the default): Green-formula gradients,
  the SP-V limiter (or none) and a predictor-corrector step, ~4.5x the cost
  of first order. Sod on the same slab: L1 density error 0.0072 (first
  order: 0.0195), flow still exactly 1D. Noh and Saltzman run at second
  order too, with smaller errors than first order. With SP-V, an entropy
  limiter (Task 39b) gives a cell a first-order velocity reconstruction
  where a stage's entropy production would be negative and outweigh its
  pdV work
- `scripts/convergence.py`: runs Sod, Noh and Saltzman at 50/100/200 cells,
  LeBlanc at 225/450/900, Sedov at 30/60/120, Kidder at 10/20/40 and
  Guderley at 50/100 (and 200 to t = 0.6) (`decks/convergence/`) at both
  orders, tabulates L1 density errors and rates, checks the v0.2 and v0.3
  gates and plots error against resolution
- `scripts/make_report.py`: every V&V table and figure in one command
  (v0.2, Taylor-Green, v0.3, the v0.4 AMR gate), the expensive runs
  behind `--expensive` (~3 h on 2 cores; ~20 min without). Tables go to
  `build/report/report.md`, figures to `docs/figures/`, and the dumps are
  kept and reused while their decks are unchanged
- LeBlanc shock tube (`decks/leblanc.json`, v0.3): runs at both orders
  through the 1e9 pressure ratio. On a uniform mesh the shock lands
  0.3-0.4 ahead of the exact one at 900 cells: start-up entropy in the few
  heavy cells at the contact, which a uniform mesh resolves only at ~10^4
  cells. With that layer refined (`mesh.x_segments`,
  `decks/convergence/leblanc_layer_*.json`) the shock is within 0.013 at
  order 2 and the v0.3 gate passes. `scripts/leblanc_1d.py` (an independent
  1D model of the first-order step) shows it (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Cylindrical Sedov (`decks/convergence/sedov_*.json`, v0.3, a point
  blast set with `initial.energy_spike`): runs at both orders with the
  shock within 0.01 of the exact r = 1 at 120x120, second order 1.8-2.2x
  more accurate than first (see [docs/vv_catalog.md](docs/vv_catalog.md))
- Kidder's isentropic shell compression (`decks/convergence/kidder_*.json`,
  v0.3, `initial.kidder` on a polar quarter shell, Kidder's pressure law on
  both surfaces): runs to h = 1/2 at both orders, the shell's radii within
  0.6% (order 1) and 0.02% (order 2) at 40x160, order 2 2-9x more
  accurate than order 1 and symmetric to round-off. The v0.3 gate passes on
  it (Task 23d): order 2's entropy error (max |P / rho^gamma - 1|) is 0.005
  at 40, within 1e-2, with SP-V taking the pressure boundaries' nodal
  values as controls (Task 23b), and among them the previous step's
  boundary velocity (Task 23d). The thesis's MM limiter (Task 23c, removed
  in Task 24b) did not pass (entropy 0.033 at 40, and less accurate than SP-V; see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Guderley's converging shock (`decks/convergence/guderley_*.json`, v0.3,
  `initial.radial_profile` from ExactPack's profile rescaled to
  Caramana-Whalen time, on a polar quarter disc down to the axis): the
  shock within 0.002 (order 1) and 0.006 (order 2) of the exact 0.2607 at
  t = 0.6, order 2 below order 1 at 0.6 and after the reflection (t =
  0.9). The finest mesh is 100 cells on r in [0, 2]: after the collapse the
  axis cells set dt, so 200 to t = 0.9 would take hours (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Kidder and Guderley in 3D (Task 45, DoD item 2): on 4 z layers
  (`decks/convergence/{kidder,guderley}_z4_*.json`) beside their slabs,
  compared by `python3 scripts/cylindrical_3d.py` (~2.5 h). Kidder's
  numbers equal the slab's to the printed digits at both orders (within
  4e-11), so v0.3's Kidder bounds hold in 3D; Guderley's too, but at 100,
  order 2, where SP-V's factor at a speed maximum amplifies the layers'
  round-off (L1 at t = 0.9 0.08% apart; see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Sedov on the cube (Task 46, thesis Sec. 3.5): `initial.energy_spike`'s
  point form (`energy`, into the cells with a node at the point) and
  `decks/spherical/sedov_cube_*.json`, [0, 1.2]^3 in 20^3 to 80^3 cells,
  measured against ExactPack's spherical Sedov
  (`tests/oracle_data/sedov_sphere.json`) by `python3
  scripts/spherical_3d.py` (20 and 40, ~2 h; 80^3 at order 2 with
  `--sizes 80`, ~6.5 h). Every run reaches t = 1 with the shock within
  0.011 of 1, and the six permutations of x, y, z agree to round-off;
  the thesis's node crossing on the axes and non-convex cells at 45
  degrees are reproduced, around the origin cell (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- p4est and libsc (v2.8.8) in the build, single rank (Task 33): the
  `forest` module builds a brick of trees, refines, 2:1 balances and
  iterates over it
- The forest as the solver's mesh (Task 34): `mesh.producer: "forest"`
  meshes the deck's box as a p4est brick of one tree per cell, the same
  nodes as the hand-rolled mesh in p4est's numbering. Every deck in
  `decks/` runs on it except Guderley's (its polar axis stays on the
  hand-rolled mesh). The runs match the hand-rolled ones cell by cell to
  1e-10 in density, with one exception traced to a round-off switch
  (Noh at order 1, 1.2e-9)
- Hanging nodes (Task 35): `mesh.refine` refines a forest deck in boxes at
  t = 0, then 2:1 balances it. Cells next to finer ones become polyhedra
  with face- and edge-hanging nodes (paper Sec. 4.2.3), and the scheme runs
  on them at both orders. A state at rest stays at rest, mass, energy and
  volume are conserved to round-off, and a 1D Sod across a 2x jump matches
  the same jump without hanging nodes to round-off at first order. The
  paper's uneven-mesh Sod (Sec. 6.1, Fig. 17) is `decks/sod_uneven.json`
  (see [docs/vv_catalog.md](docs/vv_catalog.md))
- Single-material remap and indirect Euler (Task 36): the swept-face remap
  of paper Sec. 3 (`src/remap/`), first or second order (least-squares
  gradients with ghost images at walls, Barth-Jespersen, surrogate prisms,
  flux-corrected, total energy conserved), sub-stepped when a move is too
  large. `"ale": {"mode": "euler"}` remaps every step back to the initial
  mesh. Mass, momentum and total energy are conserved to round-off, and a
  uniform state is unchanged. Sod 200x4x4 in Euler mode
  (`decks/sod_euler.json`) gives the paper's Fig. 19: L1 3.70e-3 with the
  second-order remap, 9.69e-3 with the first, against 3.53e-3 in Lagrange
  mode, the flow 1D to round-off (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Refinement and coarsening (Task 37): `"amr"` regrids a forest deck
  every few steps, by static regions or by the paper's
  criteria (Task 38, below). It covers the paper's node placement and
  volume-conserving preprocessing (Sec. 5.1, Algs. 1-2) and the AMR remap
  (Sec. 5.2, first or second order). A coarsening that would tangle is
  refused and logged. Every new cell has the volume of what it replaced,
  mass, momentum and total energy are conserved to round-off, and a refine
  then coarsen gives back the mesh and the state (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- AMR criteria and Lagrange-AMR (Task 38): `"amr": {"criterion": ...}`
  refines and coarsens by the paper's Ao2 or Adiff (Sec. 5.3), with a
  buffer of refined cells, after adapting the mesh to the initial state.
  The v0.4 gate's Lagrange-AMR decks are in `decks/amr/` (Sod,
  Woodward-Colella, Sedov), checked by `python3 scripts/amr_gate.py`
  against their uniform comparators (see
  [docs/vv_catalog.md](docs/vv_catalog.md))
- Euler-AMR (Task 39): `"amr"` with `"ale": {"mode": "euler"}` regrids the
  Euler mesh after the step's remap, and later steps remap back to the
  regridded mesh. The gate's Euler items 1-3 pass (`amr_gate.py --modes
  euler`): Sod Euler-AMR within 1.1x of the uniform Euler run's L1 with at
  most 29% of its cells, and Woodward-Colella Euler-AMR at 0.4x the uniform
  125 Euler run's
- The thin slab through AMR (Task 40b, gate item 6, gated): the remap's
  least squares leave a cell's coarser neighbors out, so a regrid no longer
  parts the layers of a slab, and Sod-AMR stays 1D to round-off in both
  modes. Since Task 42 Woodward-Colella Euler-AMR does too, gated again:
  the remap's flux correction scales each face's mass, momentum and
  kinetic energy by one coefficient and its internal energy by another,
  so round-off in the internal energy no longer moves the momentum
  ([docs/decisions.md](docs/decisions.md), "FCR"). Sedov-AMR does not
  (SP-V's velocity factor; Tasks 40c and 43: two splits of it kept a
  uniform slab at round-off but made gated errors worse, Sedov 120's by 17%
  and 30% (25% and 39% against the first Sedov oracle, Task 46b); removed
  in Task 43), nor quite Woodward-Colella-AMR
  in Lagrange mode (the scheme's own round-off at the density spike, 8.5e-12
  apart, Adiff 1.1e-11, against the uniform run's 1.0e-11): reported there
  ([docs/backlog.md](docs/backlog.md), Tasks 40b, 40c, 42 and 43)
- Numerical failure policy (Task 39): a second-order step that fails
  (tangled cell, negative internal energy, Newton failure), inside it or
  in its own result (Task 39c), is redone at first order with the same
  dt, logged and counted. A safety net since
  Task 39b: the entropy limiter removed the cause of Woodward-Colella's
  failure in Euler mode, and no gate run needs it
- MPI (Task 40): from the MPI build (`cmake --preset mpi`, needs
  `libopenmpi-dev`; [docs/SETUP.md](docs/SETUP.md)), `mpiexec -np N
  build-mpi/src/app/hydro_run deck.json` runs a forest deck on N ranks.
  Each rank holds its cells and a layer of ghosts (p4est's, paper Sec.
  4.2.2), regrids repartition the leaves with families kept together,
  and every dump and log is the one-rank run's, bit for bit: every forest
  deck on 1, 2 and 4 ranks in ctest, the AMR gate decks, the forest
  benchmark against its reference hashes. On this 2-core machine 2 ranks
  run 1.6-1.8x faster than one. The structured mesh and probes run on one
  rank
- Multi-block forest (Task 47; `forest::Block`): blocks, each a brick of trees with its own mapping and
  boundary tags, glued in any orientation by naming their corners, as
  p4est's coarse connectivities are; edges with 3 trees, as on the
  eighth sphere's junction, included. Nodes and faces are matched across
  blocks through p4est's face, edge and corner transforms, also between
  MPI ranks (tested on 2, 3 and 4), and AMR regrids across them. Two
  cubes glued in each of the 24 rotations give the brick of the same box,
  and the scheme and a regrid on them match it to round-off; a
  three-block quarter disc keeps a state at rest and conserves mass,
  volume and energy
- The v0.5 meshes as decks (Task 48; `mesh.layout`, `forest/layouts.hpp`):
  the paper's eighth sphere (a cube at the origin and three sectors,
  radial layers refined at t = 0: 20 x 64, 40 x 128, 80 x 256 cells along
  a radius x per great circle) and Georges' eighth shell (the three
  sectors, n x 2n x 2n each), both mapped onto themselves bit for bit by
  the six permutations of x, y, z, their volumes converging at second
  order. Sedov on the eighth sphere in `decks/spherical/sedov_eighth_<n>.json`
- Kidder's spherical shell on the eighth shell (Task 49, thesis Sec. 3.6;
  `decks/spherical/kidder_shell_<n>.json`, gamma = 5/3), run and measured
  by `python3 scripts/kidder_shell.py` (~5.1 h). At 40 cells along the
  radius the mean radii are within 0.40% (order 1) and 0.02% (order 2) and
  order 2 has the lower density error, but it jets at the junction of the
  three blocks (Status, above; [vv_catalog](docs/vv_catalog.md))
- Taylor-Green vortex (`decks/taylor_green.json`, with the prescribed
  energy source that keeps it stationary): the second-order scheme
  converges at order ~2 on this smooth flow (L1 pressure order 1.95 at
  160×160), with errors within 25% of Georges' thesis's Table 3.1(b).
  `scripts/taylor_green_convergence.py` tabulates errors and orders

## Out of scope for v1.0

Multi-material remap, free ALE rezoning, radiation, drive coupling and
burn physics (single-material remap is in, for AMR: v0.4). See [docs/roadmap.md](docs/roadmap.md) for the reasons.

## Build and test

Requires CMake ≥ 3.20 and C and C++17 compilers. The first configure
fetches Catch2, nlohmann::json, libsc and p4est from GitHub (p4est and
libsc are C; libsc uses the system's zlib if it finds one).

```
cmake --preset default        # build/: optimized, with debug symbols
cmake --build --preset default
ctest --preset default
```

For stepping through code in a debugger, use the separate unoptimized tree
`build-debug/`: the same three commands with `debug` in place of `default`.
It is about 12 times slower, so the suite takes several minutes there
(almost all of it the convergence tests) instead of about a minute.

To run Sod and plot it (the plot needs the Python environment below):

```
./build/src/app/hydro_run decks/sod.json sod_final.json
python3 scripts/plot_comparison.py sod_final.json -o sod.png
```

For Noh, Saltzman or LeBlanc, use `decks/<case>.json` and add
`--oracle tests/oracle_data/<case>.json` (for LeBlanc also
`--log density pressure`).

Oracle data (exact solutions from ExactPack) is committed under
`tests/oracle_data/`. To regenerate it:

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python3 scripts/gen_oracle_data.py [case ...]    # e.g. noh; default: all
```

[docs/SETUP.md](docs/SETUP.md) lists the verified toolchain versions and the
known setup problems.

## Layout

| Path | Contents |
|---|---|
| `src/<module>/` | One CMake target per module: `eos`, `mesh`, `bc`, `hydro`, `timestep`, `sync` (stub), `io`, `app` (`hydro_run`); `fields` (placeholder) |
| `decks/` | Example input decks |
| `tests/unit/` | Catch2 unit and integration tests |
| `tests/oracle_data/` | Exact-solution reference data (JSON) |
| `scripts/` | Oracle data generation, dump plotting, convergence tables |
| `docs/` | Project documentation, see below |

## Documentation

| File | Read it when |
|---|---|
| [roadmap.md](docs/roadmap.md) | You want the milestones, Definition of Done and known design gaps |
| [backlog.md](docs/backlog.md) | You're picking up the next task |
| [task_workflow.md](docs/task_workflow.md) | Before starting any task: sizing, stop condition, review checklist |
| [decisions.md](docs/decisions.md) | Before changing architecture: locked technical decisions |
| [deck_format.md](docs/deck_format.md) | You're writing a deck or reading a dump |
| [vv_catalog.md](docs/vv_catalog.md) | You're adding or checking a verification test |
| [SETUP.md](docs/SETUP.md) | Your build or oracle setup fails |
| [NOTES.md](docs/NOTES.md) | You want the dev log |
