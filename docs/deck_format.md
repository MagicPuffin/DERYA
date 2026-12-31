# Deck and dump formats

`hydro_run <deck.json> [dump.json]` reads a JSON deck, runs it to `t_end`
and writes the final state as a JSON dump (options: [Probes](#probes---probe---probe-node)), and the state at the deck's
`output.dumps` times if it lists any. The dump path is the second
argument, or `output.path` from the deck. Relative paths are resolved
against the current directory, except the files a deck reads
(`initial.radial_profile`), which are relative to the deck's directory. Warnings, such as the thin-slab guard, go to
stderr. A failed run exits with status 1 and reports the step and time
where it failed. From the MPI build (`docs/SETUP.md`), `mpiexec -np N
hydro_run ...` runs a forest deck on N ranks: the same dumps and log, bit
for bit, as one rank, written by rank 0; a deck on the structured mesh,
or with probes, runs on one rank only. Examples: [decks/sod.json](../decks/sod.json),
[decks/noh.json](../decks/noh.json),
[decks/saltzman.json](../decks/saltzman.json),
[decks/taylor_green.json](../decks/taylor_green.json),
[decks/leblanc.json](../decks/leblanc.json),
[decks/sod_uneven.json](../decks/sod_uneven.json). The convergence families, the
same problems at 50/100/200 cells (LeBlanc 225/450/900, uniform and with
a refined layer at the contact; Sedov 30/60/120; Kidder 10/20/40 in r;
Guderley 50/100, the cells on r in [0, 2], of a mesh to r = 3, and 200,
measured to t = 0.6 only) are in
[decks/convergence/](../decks/convergence/); run them with
`python3 scripts/convergence.py` (`--keep-dumps DIR` keeps the dumps and
logs, for plotting). Kidder and Guderley also come on 4 z layers,
`kidder_z4_<n>` and `guderley_z4_<n>` (the slab decks with 4 cells in z,
each the slab's thickness; v0.5's DoD item 2), run beside their slabs by
`python3 scripts/cylindrical_3d.py`, which compares the two. The spherical
problems in 3D are in [decks/spherical/](../decks/spherical/): Sedov on the
cube [0, 1.2]^3 at 20^3, 40^3 and 80^3 (Georges' thesis Sec. 3.5), run and
measured by `python3 scripts/spherical_3d.py` against
`tests/oracle_data/sedov_sphere.json`; and Sedov on the paper's eighth
sphere r <= 1.2 (Sec. 6.4), `sedov_eighth_<n>` at 20 x 64, 40 x 128 and
80 x 256 (`mesh.layout`, below); and Kidder's spherical shell on Georges'
eighth shell (thesis Sec. 3.6), `kidder_shell_<n>` at 10, 20 and 40 cells
along a radius, run and measured by `python3 scripts/kidder_shell.py`.

The reader rejects unknown keys, so a misspelled key is an error, not a
silently ignored setting. The parser is in `src/io/deck.cpp`.

## Deck

| Key | Type | Required | Meaning |
|---|---|---|---|
| `mesh.cells` | 3 integers ≥ 1 | yes, unless `mesh.layout` | `nx, ny, nz` |
| `mesh.min`, `mesh.max` | 3 numbers | yes, unless `mesh.layout` | Box corners; `max > min` in every direction |
| `mesh.layout` | object | no | Instead of the box, a forest of blocks (`src/forest/layouts.hpp`), the only key of `mesh` (always a forest; no `refine`, no `amr`). `{"type": "eighth_sphere", "radius": R, "cells": n}`: the paper's eighth sphere r ≤ R, x, y, z ≥ 0 (Sec. 6.4, Fig. 3), a cube at the origin and three sectors on its faces, meeting along the ray x = y = z (3 cells around each of its edges); `n` = 20 2^k cells along a radius, 64 2^k per great circle (20 x 64, 40 x 128, 80 x 256 at k = 0, 1, 2), the radial layers refined at t = 0 (the cube at level k, the sectors' layers at k, k + 1, k + 2, k + 2, k + 3 outward, Fig. 27(a)), 1948 8^k cells; spherical shells from r = R / 5 out, equiangular across each sector. `{"type": "eighth_shell", "r_inner": r0, "r_outer": r1, "cells": n}`: Georges' eighth shell r0 ≤ r ≤ r1 (thesis Sec. 3.6), the three sectors without the cube, `n` ≥ 1 cells along a radius (uniform) and 2n by 2n across each sector, 12 n^3 cells. The mesh maps onto itself under the six permutations of x, y, z. Its sides in `boundaries`: `x_min`, `y_min`, `z_min` (the planes x, y, z = 0), `outer` (the sphere r = R or r1) and, on the shell, `inner` (r = r0); walls go on the planes only, as on a polar box. Example: `decks/spherical/sedov_eighth_20.json` |
| `mesh.x_segments` | array | no | Grades the mesh in x: `[[x0, x1, n], ...]`, `n` uniform cells on `[x0, x1]` each, contiguous (each `x0` equals the previous `x1`, exactly as written), from `mesh.min[0]` to `mesh.max[0]`, the `n` adding up to `mesh.cells[0]`. Not with `mesh.perturbation`. Example: `decks/convergence/leblanc_layer_225.json` |
| `mesh.mapping` | string | no | `"cartesian"` (default) or `"polar"`: the box's x is the radius r (`mesh.min[0]` ≥ 0) and its y the angle theta in **degrees** (span at most 180, each cell less than 180), z unchanged; nodes at `(r cos theta, r sin theta, z)`. The sides keep their names: `x_min` the inner surface, `x_max` the outer, `y_min`/`y_max` the radial planes theta = `min[1]`/`max[1]`. The planes theta = 0, 90, 180 are exactly the coordinate planes. Walls go on the planes only; a curved side is `"outflow"` (a curved wall pins its nodes like an edge). With `min[0] = 0` the axis is one node per z level, the cells there triangular prisms and their `x_min` faces of zero area (any type; it acts on nothing). Works with `mesh.x_segments` (graded in r), not with `mesh.perturbation`. Regions and centroids are in the mapped x, y, z |
| `mesh.producer` | string | no | What builds the mesh of the box: `"structured"` (default), the hand-rolled generator, or `"forest"`, a p4est brick of one tree per cell (`src/forest/`). The same nodes at the same positions, bit for bit, numbered in another order (below), so the states agree to round-off, not bit for bit (`decisions.md`, "Ordering"). Not `"forest"` on a polar axis (`mapping` `"polar"` with `min[0] = 0`). Every deck in `decks/` is on the forest, except Guderley's |
| `mesh.refine` | array | no | Forest only: a static refined patch at t = 0. `[{"min": [x, y, z], "max": [x, y, z], "level": l}, ...]`, `l` in [1, 18]: every leaf whose center (in the mapped x, y, z) is in `[min, max)` is refined until it reaches `l` (the highest level of the boxes containing it); then a 2:1 balance across faces, edges and corners refines around the patch. A refined cell has 2^l cells per base cell in each direction, z included (`decisions.md`, "Thin slab on the forest"). Cells next to finer ones are polyhedra with hanging nodes (paper Sec. 4.2.3); nodes inside a base cell are placed by the box's mapping (on the arcs of a polar box). Example: `decks/sod_uneven.json` (Sod with x ≥ 0.6 refined once, paper Sec. 6.1) |
| `mesh.perturbation` | string | no | Only `"saltzman"`: each node moves in x by `(y_max - y) sin(pi (x - x_min) / (x_max - x_min))` |
| `eos.type` | string | yes | Only `"ideal_gas"` |
| `eos.gamma` | number > 1 | yes | |
| `boundaries.{x,y,z}_{min,max}` | string or object | yes, all six (a layout's own sides instead, `mesh.layout`) | `"symmetry"` (wall, `V·n = 0`), `"outflow"` (prescribed pressure = owner cell pressure), `{"type": "piston", "velocity": [u, v, w]}` (wall moving with that velocity: `V·n = u_w·n`, tangential motion free), or `{"type": "pressure", ...}`: a prescribed pressure `P*` in place of outflow's owner-cell pressure, not a wall. Either `"value": P` (≥ 0, constant) or `"law": "kidder", "p0": P0, "t_focus": t_f` (Kidder's shell, thesis Eqs. 3.13-3.14: `P*(t) = P0 h^(-2 gamma/(gamma-1))`, `h = sqrt(1 - (t/t_f)^2)`, gamma from `eos`; `P0` ≥ 0, `t_f` > 0). A law is evaluated at each stage's time: `t^n` at order 1, `t^n` and `t^n + dt` at order 2. The run fails at the first stage at `t ≥ t_f` |
| `initial.background` | state | yes | State of every cell not in a region |
| `initial.regions` | array | no | Each item has `min`, `max` (3 numbers) and the state keys. A cell whose centroid (on the perturbed mesh) is in `[min, max)` takes the state. Later regions override earlier ones |
| `initial.energy_spike` | object | no | A point blast on top of `background` and `regions` (Sedov), in one of two forms. In x-y, a line source along z: `{"at": [x, y, z], "energy_per_length": E}` (E > 0). E times the slab thickness `mesh.max[2] - mesh.min[2]` goes, as internal energy, into the cells with a node on the line through `at` parallel to z (in x-y to 1e-12 of the box size; `z` is not used). On a slab one cell thick these are the cells with a node at `at`; on a forest refined in z, those of every layer. At least one cell must have a node on the line. Example: `decks/convergence/sedov_30.json` (the corner cell at the origin of the quarter plane). In 3D, a point source: `{"at": [x, y, z], "energy": E}` (E > 0), the total energy E into the cells with a node at `at` (to 1e-12 of the box size); at least one must have. Example: `decks/spherical/sedov_cube_20.json` (the corner cell at the origin of the cube). Exactly one of `energy_per_length` and `energy` (on a `mesh.layout`, `energy`: there is no slab). Either way the energy is split by mass so the cells share one eps, and it replaces their background internal energy |
| `initial.taylor_green` | object | no | Instead of `background`, `regions` and `energy_spike`: the Taylor-Green vortex (Georges' thesis Eqs. 3.4-3.5) at each cell's centroid, `V = c1 (sin πx cos πy, -cos πx sin πy, 0)`, `P = density c1² / 4 (cos 2πx + cos 2πy) + c2`, `rho = density`. Keys `density` (> 0), `c1`, `c2`, each default 1; `c2` must exceed `density c1² / 2` |
| `initial.kidder` | object | no | Instead of `background`, `regions`, `energy_spike` and `taylor_green`: Kidder's isentropic shell (Georges' thesis Eq. 3.10) at each cell's centroid radius r, `rho^(gamma-1)` linear in `r^2` from `rho_inner` at the inner surface to `rho_outer` at the outer, `P = rho^gamma`, at rest. Keys `rho_inner`, `rho_outer` (> 0, default 1 and 2); the shell is the mesh's: cylindrical, r in x-y, on a box with `mesh.mapping: "polar"` and `mesh.min[0] > 0`, or spherical, r = \|x\|, on `mesh.layout`'s `eighth_shell`. The boundary laws are separate keys: `"law": "kidder"` with `p0` = `rho_b^gamma` and `t_focus` from thesis Eq. 3.12. The closed form is an exact solution only at gamma = 2 on the cylindrical shell and 5/3 on the spherical one (`decisions.md`). Examples: `decks/convergence/kidder_10.json`, `decks/spherical/kidder_shell_10.json` |
| `initial.radial_profile` | string | no | Instead of `background`, `regions`, `energy_spike`, `taylor_green` and `kidder`: a radial profile from a table, the path of a profile file (relative to the deck's directory). At each cell's centroid radius r in x-y: `rho(r)`, `P(r)` and the radial velocity `u(r)`, `V = u (x, y, 0) / r` (zero at r = 0). The file is in the format of `tests/oracle_data/guderley.json`: `{"gamma": g, "profiles": [{"t": t, "x": [...], "density": [...], "velocity": [...], "pressure": [...], "jumps": [...]}, ...]}`; the deck takes the profile at `t` = 0, `x` the radii (increasing, ≥ 0), `density` > 0, `pressure` ≥ 0, `jumps` optional; `gamma`, if present, must equal `eos.gamma`. Linear between samples, except that between two samples with a jump in between, a point takes the sample on its own side (at the jump, the outer one). A centroid outside the samples' range is an error. Example: `decks/convergence/guderley_50.json` |
| `source` | string | no | Energy source added to the total energy equation. Only `"taylor_green"` (thesis Eq. 3.6, with `initial.taylor_green`'s constants and `eos.gamma`; requires that block), which keeps the vortex stationary |
| `time.t_end` | number > 0 | yes | The last step is cut so the run ends exactly at `t_end` |
| `time.dt_initial` | number > 0 | no | `dt^0 = min(dt_initial, CFL)`. Default: CFL alone. A cold gas needs it |
| `time.cfl`, `time.volume_fraction`, `time.max_growth`, `time.dt_max` | numbers | no | Timestep controller (`decisions.md`, "Lagrangian timestep"). Defaults 0.25, 0.1, 1.01, ∞ |
| `time.max_steps` | integer ≥ 1 | no | Fail if `t_end` is not reached in this many steps. Default: no limit |
| `scheme.order` | integer, 1 or 2 | no | 1: first-order step (paper Sec. 2.2). 2: second order (paper Sec. 2.3): reconstructed pressure and velocity with a predictor-corrector step, about 4.5 times the cost. A second-order step that fails (tangled cell, negative internal energy, Newton failure) is redone at first order with the same dt, logged and counted in the summary line (`decisions.md`, "Numerical failure policy"). Default 1 |
| `scheme.limiter` | string | no | Order 2 only: `"sp-v"` (paper Eqs. 7-8) or `"none"` (unlimited gradients, for convergence tests on smooth flows; nothing limits them at shocks). Default `"sp-v"` |
| `ale.mode` | string | no | `"lagrange"` (default): the mesh moves with the flow. `"euler"`: indirect Euler (paper Sec. 6.2), a step of the deck's `scheme`, then the swept-face remap (`src/remap/`, paper Sec. 3) of the state back to the initial mesh, every step; the dumps are on the initial mesh (with `amr`, on the mesh of the last regrid). No piston boundary. The summary line counts the remaps (a move too large for one is split, `decisions.md`, "Remap"), the faces the FCR limited, the cells whose mass and momentum corrections it limited by the corrected internal energy's lower bound (Eq. 18), and the cells whose coefficient it zeroed (a safety net). Example: `decks/sod_euler.json` |
| `ale.remap_order` | integer, 1 or 2 | no | The remap's order: 1, first-order upwind; 2, limited least-squares reconstructions and the FCR. Default 2 |
| `amr.regions` | array | `amr` needs this or `amr.criterion` | Regridding during the run (paper Sec. 5, `src/amr/`), forest only. In Euler mode (`ale.mode` `"euler"`) the regrid follows the step's remap, and every later step remaps back to the regridded mesh (Euler-AMR). Static regions: `[{"min": [x, y, z], "max": [x, y, z], "level": l, "from": t0, "until": t1}, ...]`, `l` in [0, 18], `from` ≥ 0 (default 0), `until` > `from` (default ∞). At each regrid, at the end time t of the step, a cell's target level is the highest `level` of the regions active at t (`from` ≤ t < `until`) whose box `[min, max)` contains its centroid (the mean of its nodes), else 0. Each cell moves one level towards it per regrid: refined below it, coarsened above it if its whole family of 8 is, then a 2:1 balance. New nodes go to means of the parent's corners (Alg. 1), and the old mesh is first adjusted so that both meshes tile the same volume. A coarsening whose coarse cell would be tangled is refused, logged with the step and time, and counted. Where the preprocessing would move a node of a cell the flow has left non-star, the flags around it are dropped for that regrid ("held"). The summary line counts the regrids, refinements, coarsenings, refusals, holds, refinements that fell back to first order, and the preprocessing's remaps, and gives the most cells after a regrid and the largest relative changes of mass, momentum, total energy and volume across a regrid; progress lines give the cell count (`decisions.md`, "AMR"). Probing an AMR run is refused (the ids change) |
| `amr.criterion` | object | `amr` needs this or `amr.regions` | The paper's criteria (Sec. 5.3, `decisions.md`, "AMR criteria") in place of regions: `{"type": "ao2" or "adiff", "threshold": T, "max_level": l, "coarsen_ratio": eps_T, "buffer": n}`, T > 0, l in [1, 18], eps_T in [0, 1) (default 0.2), n ≥ 0 (default 1). At each regrid a cell whose metric exceeds T while the flow moves around it (some cell sharing a node has \|V\| / a > 1e-6), and the cells within n node neighborhoods of it, are refined below level l; any other cell whose metric is below eps_T T is coarsened if its whole family is. At t = 0 the mesh is first adapted to the initial state, refinements only, every cell counted as moving, up to l times, the initial state sampled on each new mesh. Example: `decks/amr/sod_amr.json`, and the v0.4 gate's other decks in `decks/amr/` (`scripts/amr_gate.py`) |
| `amr.stride` | integer ≥ 1 | no | Steps between regrids: a regrid follows every `stride`-th step, except one ending on `t_end`. Default 10 |
| `amr.remap_order` | integer, 1 or 2 | no | Order of the regrid's remaps (the preprocessing's swept-face remap, and the AMR remap onto refined cells). Default 2 |
| `output.path` | string | no | Dump path when the command line gives none |
| `output.log_every` | integer ≥ 0 | no | Steps between progress lines on stdout, 0 for none. Default 100 |
| `output.dumps` | array | no | Intermediate dumps, `[{"t": t, "path": p}, ...]`, `t` strictly increasing inside `(0, t_end)`. The step before each `t` is cut to land on it (as the last on `t_end`), and the state there is written to `p` (relative to the current directory), with a line on stdout. The dump at `t` is bit for bit the final state of the same deck run to `t_end = t`. The growth limit on dt applies to the stable dt, so a cut step does not slow the next |

A **state** is `density` (> 0, required), `pressure` (≥ 0, required) and
`velocity` (3 numbers, default zero). The specific internal energy is
`P / ((gamma - 1) rho)`.

To tabulate Taylor-Green pressure errors and orders over several meshes
against the thesis's Table 3.1(b):
`python3 scripts/taylor_green_convergence.py [--sizes 10 20 40 80] [--order 2] [--limiter none]`.

The **thin-slab guard** warns when a direction with a single cell is
thinner than the smallest cell of the multi-cell directions, because
`lambda_c` would then limit dt for no physical reason. On a polar mesh the
theta cells count as arcs, the shortest at the middle of the innermost
ring.

## Dump (`"format": "hydro-dump-0"`)

| Key | Contents |
|---|---|
| `t`, `steps` | Time and number of steps taken |
| `cells.centroid_{x,y,z}` | Mean of the cell's nodes: its 8 corners, and its hanging nodes on a refined forest (so not the volume centroid of a cell with hanging nodes) |
| `cells.volume`, `cells.mass`, `cells.density` | |
| `cells.velocity_{x,y,z}` | |
| `cells.pressure`, `cells.internal_energy` | Specific internal energy `E - |V|^2/2` |
| `nodes.{x,y,z}` | Node coordinates |

All arrays are in mesh order: the structured numbering of
`src/mesh/mesh.hpp`, or on the forest p4est's order of the cells (trees
along the brick's space-filling curve; on a layout, block after block), the nodes in the order the cells'
corners first reach them (`src/forest/forest.hpp`). This snapshot is enough
for plotting and comparison but not for restart: it has no connectivity or
boundary types. The restart schema is deferred to v1.0 (`roadmap.md`).

## Probes (`--probe`, `--probe-node`)

`hydro_run deck.json [dump.json] --probe CELL [--probe CELL ...] [--probe-node NODE ...] [--probe-out PATH]`
traces cells and nodes through the run, for debugging. Both flags repeat.
The lines go to `PATH`, else to stderr, one JSON object per line: each
probed cell in the order given, then each probed node, at step 0 (the
initial state, `dt = 0`) and after every step. A run that fails stops
after the lines of its last good step, the state the failing step started
from.

| Line | Keys |
|---|---|
| Cell | `cell`, `step`, `t`, `dt`, `centroid` (3), `volume`, `mass`, `density`, `velocity` (3), `pressure`, `internal_energy`, `sound_speed` |
| Node | `node`, `step`, `t`, `dt`, `position` (3), `velocity` (3: the `V_p` the step moved the node with; `null` at step 0) |

The values are computed as in the dump, so the last step's lines equal the
dump's entries exactly. Probing does not change the run: the dump is
byte-identical with and without probes. Ids are in mesh order. On the
structured mesh, cell `i + nx (j + ny k)` and node
`i + (nx + 1) (j + (ny + 1) k)`, except on a polar mesh down to r = 0,
where each level's axis is one node (that of `j = 0`) and the later nodes
close up (`src/mesh/mesh.hpp`). On the forest they follow p4est's order
(the dump section); to probe by structured position, run the deck with
`"producer": "structured"`. An id outside
the mesh fails the run (status 1) before the first step; a value that is
not a non-negative integer is a usage error (status 2). Each step with a
probed cell costs one more geometry and thermo pass over the mesh. Probes
run on one rank: under `mpiexec` with more, the run fails before the first
step.

To compare a dump with an exact solution:
`python3 scripts/plot_comparison.py DUMP [DUMP ...] [--oracle FILE] [--labels L ...] [--gamma G] [--log PANEL ...] [--xlim X0 X1] [-o PNG]`
(defaults: the Sod oracle, the file names as labels, the oracle's gamma or
1.4, linear axes, the meshes' extent, `comparison.png`; `--log` takes
`density`, `pressure`, `internal_energy`). Up to four dumps overlay, e.g. order 1 and order 2
of one deck. Kidder's density scatter and shell radii against time, over
the closed form: `python3 scripts/plot_kidder.py [--size 10] [--unlimited]`.
