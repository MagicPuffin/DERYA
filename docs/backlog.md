# Backlog

This file is the source of truth for "what's next," not the chat history.
Update the checkboxes as tasks land.

- **v0.1** (Tasks 0-8, done): first-order Lagrangian hydro. Acceptance bar
  (from `roadmap.md`): Sod, Noh, Saltzman pass at 1 resolution, no AMR, no
  p4est.
- **v0.2** (Tasks 9-15, done): second-order extension, paper Sec. 2.3.
- **v0.3** (Tasks 16-25, done): Sedov, Kidder, Guderley, LeBlanc, in 2D.
  Gate met (Task 25); its wording awaits Luca's agreement.
- **v0.3.5** (Tasks 26-30, done): performance on one machine, serial
  and OpenMP; MPI comes with p4est in v0.4 (`roadmap.md`). Gate met
  (Task 30); Sedov 120's ~15 min target missed (19.5 min), reason in
  `roadmap.md`.
- **v0.4** (Tasks 31-41, below; setups decided and gate agreed in Task 31):
  p4est, single-material remap, Lagrange-AMR and Euler-AMR, MPI. Met
  (Task 41); Tasks 42 and 43 after it.
- **v0.5** (Tasks 44-52, below; setups decided and gate agreed in Task
  44): genuinely 3D problems, cylindrical geometry, the
  paper's spherical Sedov on an eighth sphere, a multi-block forest
  (`roadmap.md`).

## Task 0 — Repo & toolchain bootstrap — ✅ DONE
- [x] CMake skeleton, Catch2 v3.7.1 + nlohmann::json v3.11.3 via FetchContent
- [x] Toolchain smoke test green
- [x] ExactPack installed from GitHub (not on PyPI), `matplotlib` added to
      `requirements.txt` (ep_riemann imports pyplot at module load)
- [x] `scripts/gen_oracle_data.py` → `tests/oracle_data/sod.json`,
      reproducible to within 1 ulp across machines, **not** bit-for-bit:
      regenerating on Luca's machine changes 6 of 804 values by 1 ulp (max
      relative difference 2.1e-16); repeat runs on one machine are identical.
      The committed file stays the reference; regression tests must compare
      with a tolerance (see `docs/SETUP.md`)
- [x] Pushed to GitHub (`DERYA`)

## Task 1 — EOS module (`src/eos/`) — ✅ DONE
- [x] `EOS` interface: `pressure(rho, eps)`, `sound_speed(rho, eps)`
- [x] `IdealGasEOS`, header-only, in `src/eos/eos.hpp`
- [x] Test passes: p=(γ-1)ρε=1.0, a=√1.4 for ρ=1.0/ε=2.5/γ=1.4 (note: the
      original task prompt had a wrong expected value, 1.5 — correctly
      caught and flagged rather than "fixed" by editing the test to match)

## Task 2 — Mesh module (`src/mesh/`) — ✅ DONE
- [x] `Mesh` type + test for a structured mesh: node/cell/face counts and
      connectivity (interface + test only). First built as a 2D quad mesh,
      then generalized to 3D-native hexahedra per `decisions.md` ("Mesh is
      3D-native"): `(i,j,k)` indexing, `nz` defaults to 1. Test asserts the
      2×2×1 case (18 nodes, 4 cells, 20 faces, cell 0 corners
      {0,1,4,3,9,10,13,12}) plus a 3×2×2 case and face-orientation checks
- [x] Implement `generate_structured_mesh()` to pass the above
- [x] Test: face-area vector (paper Eq. 5) on one known cell of the generated
      mesh. Eq. 5 is per node of each face (S_pf n_pf, face split into
      triangles around its barycenter p*_f), so a rectangular face alone
      can't tell it from an even A/4 split; the test adds a trapezoidal face
      (hand-derived 5/12, 1/3 weights) plus closure and GCL volume checks
- [x] Implement it: `face_area_vectors(mesh, f)`, oriented out of the owner

## Task 3 — Boundary conditions (`src/bc/`) — ✅ DONE
- [x] Interface. The placeholder `BoundaryCondition::apply(mesh, fields)`
      was replaced before starting: EUCCLHYD applies BCs at boundary nodes,
      on the nodal system `M_p V_p = B` (Eq. 4), not on cell fields (see
      `decisions.md`, "Boundary conditions act on the nodal solver"). One
      `BoundaryType` per domain side (`BoundarySet`), keyed by the new
      `Mesh::face_boundary` side tag (flagged mesh edit, tested)
- [x] Reflecting/symmetry BC: `wall_normals()` (per-node orthonormal wall
      normals; coplanar faces count once) + `solve_nodal_velocity()`
      (Lagrange-multiplier solve with `V_p . n = 0`, 0-3 walls). Needed for Noh
- [x] Outflow BC: `apply_pressure_bcs()`, prescribed pressure P* = owner
      cell pressure, `B_p -= P* S_pf n_pf`. Test includes a uniform state at
      rest staying at rest under outflow + symmetry. Needed for Sod
- [x] (Kidder's boundary waited for its own task batch: a prescribed,
      time-dependent pressure, an extension of the outflow BC; done in
      Task 21)

## Task 4 — Core Lagrangian solver (`src/hydro/`) — ✅ DONE
First-order EUCCLHYD step, paper Sec. 2.2, in `src/hydro/hydro.{hpp,cpp}`
(namespace `hydro::lagrangian`; `hydro::hydro` was ambiguous under `using
namespace hydro`). Links `mesh`, `bc`, `eos`. Tests in `tests/unit/test_hydro.cpp`.
- [x] Vec3: `mesh::Vec3` shared by all modules (`bc::Vec3` aliases it). Index
      stays a plain `int32`; the ghost-flag addressing is deferred to v0.4,
      when there are ghosts to address
- [x] Face-area vector (Eq. 5): already `mesh::face_area_vectors` (Task 2)
- [x] Corner geometry: `cell_face_vectors()` (outward S_pf n_pf per cell,
      local face, face node), `corner_vectors()`, `cell_volume()`. Tests:
      owner/neighbor signs, closure, GCL (n_cp = dV_c/dx_p by finite
      differences on a distorted mesh), box and non-planar volumes
- [x] State + impedance (Eq. 3): `HydroState` (moving mesh, SoA m_c, V_c,
      E_c), `make_state()`, `cell_thermo()` (rho, P, Z = rho a; throws on
      non-positive volume)
- [x] Nodal solver (Eq. 4): `assemble_nodal_system()` over all faces, then
      `nodal_velocities()` = `bc::apply_pressure_bcs` + `bc::solve_nodal_velocity`.
      Tests: hand-computed corner M/B; uniform flow gives V_p = V_c at every
      node on a distorted mesh (symmetry + outflow, and all outflow)
- [x] Corner forces with P_cfp (Eq. 3), momentum + energy update (Eq. 1),
      node update (Eq. 2): `corner_forces()`, `update_cells()`,
      `move_nodes()`, all forward Euler, composed in `lagrangian_step(s, bcs,
      eos, dt)` (dt comes from Task 5)
- [x] Integration tests: uniform rest state stays at rest; closed
      symmetry box conserves mass, total energy and volume to round-off
      (1e-13) over 50 steps of a non-uniform state; Sod on a 100x2x2 slab to
      t = 0.2 with fixed dt stays exactly 1D and has L1 density error 0.0202
      vs `sod.json` (converges at order ~0.6 over nx = 50-400; bound 0.025)
- [x] Before Noh: a cold gas (eps = 0) gives a = 0, Z = 0 and a singular M_p.
      Decided: two-shock impedance, solved by per-node Newton (Task 4b,
      `decisions.md`)

## Task 4b — Two-shock impedance (`src/eos/`, `src/hydro/`) — ✅ DONE
Files: `src/eos/eos.hpp`, `src/hydro/hydro.{hpp,cpp}`,
`tests/unit/test_{eos,hydro}.cpp`.
- [x] `EOS::shock_coefficient(rho, eps)`; ideal gas `(gamma+1)/2`
- [x] `CellThermo` carries `sound_speed` and `shock_coefficient` instead of
      a per-cell impedance; `corner_impedances(s, faces, thermo, V_p)` gives
      `Z_cfp`, which `assemble_nodal_system` and `corner_forces` take
- [x] `nodal_velocities(s, faces, thermo, bcs)`: per-node Newton solve of
      Eq. 4. Tests: two cold slabs colliding (density ratio 4) give the
      two-shock interface velocity 2/3; uniform cold flow gives V_p = V_c
- [x] Existing tests still hold (Sod L1 0.0202 at nx = 100, unchanged to 3
      digits); planar Noh smoke test (100 cells, gamma = 5/3, t = 0.6):
      plateau rho within 1% of 4, energy conserved to 1e-12, L1 density
      error 0.0188, first order over nx = 50-400
- [x] Flagged addition: `cell_thermo` clamps eps = E - |V|^2/2 to 0 when it
      is negative by round-off (1e-13 of the kinetic energy) and throws
      beyond that. A cold, moving gas gave eps = -5.6e-17, so a = NaN; the
      acoustic solver would have hit it too
- Cost: Newton takes ~3-4 iterations per step, so Sod runs ~3.8x slower
  (15 s vs 4 s in the test suite). Lagging Z from the previous step is the
  fallback if this matters later

## Task 5 — Timestep/CFL controller (`src/timestep/`) — ✅ DONE
Files: new `src/timestep/`, new `src/sync/` (header-only `global_reduce`),
`src/CMakeLists.txt`, `tests/unit/CMakeLists.txt`, new
`tests/unit/test_timestep.cpp`. Flagged: `src/hydro/hydro.{hpp,cpp}`
(`lagrangian_step` returns the V_p it used, for the volume criterion).
Criteria in `decisions.md` ("Lagrangian timestep").
- [x] CFL-limited dt test on a trivial single-cell case, known analytic value
      (box cell 2x1x0.5, a = 1: dt = C_cfl * 0.5); volume criterion on an
      expanding cold cell (V_p = x_p: dV/dt = 3V, dt = C_V / 3); growth
      limit and dt_max; cold uniform flow has no CFL/volume limit
- [x] Implement, wired through a (no-op for now) `global_reduce`:
      `timestep::stable_dt(s, eos, V_p, dt_prev, params)`,
      `timestep::characteristic_length()`, `sync::global_reduce()`. A rigid
      translation's dV/dt is only zero to round-off, so rates below 1e-12 of
      their terms count as zero
- Checked outside the suite (a scratch driver, as Task 6 will do): Noh from
  a cold start with dt^0 = 1e-4 takes 856 steps, dt growing to 8.2e-4 (the
  CFL limit of the compressed post-shock cells), L1 0.0194 vs 0.0188 with
  the fixed dt = 5e-4

## Task 6 — Driver & first real run (`src/app/`, minimal `src/io/`) — ✅ DONE
Files: new `src/io/` (`deck`, `dump`), new `src/app/` (`driver`, `main.cpp`
→ `hydro_run`), `src/CMakeLists.txt`, `tests/unit/CMakeLists.txt`, new
`tests/unit/test_driver.cpp`, new `decks/sod.json`, new
`scripts/plot_comparison.py`, new `docs/deck_format.md`.
- [x] Minimal JSON deck schema for Sod (`docs/deck_format.md`): structured
      mesh, ideal gas, one BC per side, background state plus boxes
      (density, velocity, pressure), time control, output. Unknown keys are
      errors, naming the key. Tests: valid deck and defaults, 12 rejections
- [x] `hydro_run <deck.json> [dump.json]`: `app::initial_state()` +
      `app::run()` (stable_dt → lagrangian_step, last step cut to land on
      t_end, `max_steps` cap, failures rethrown with step and time). Tests:
      region assignment, exact t_end, max_steps, a failing first step
- [x] Minimal dump (`io::write_dump`, JSON "hydro-dump-0"): per-cell
      centroid, volume, mass, rho, V, P, eps, plus node coordinates. Not a
      restart file (no connectivity or BCs)
- [x] **First integration milestone:** the test runs the `hydro_run`
      executable on `decks/sod.json` (100x2x2) and compares the dump with
      `sod.json`: 211 steps, L1 density error 0.0195 (bound 0.021; 0.0202
      with the fixed dt of the `lagrangian_step` test), flow exactly 1D.
      ~11 s in the Debug build
- [x] Thin-slab guard: `io::thin_slab_warnings()`, run by `parse_deck`,
      printed by `hydro_run` to stderr. Test: a 0.005-thick z extrusion
      with dx = 0.01 warns; cubic cells, the 100x2x2 slab and an all-1 mesh
      do not
- [x] `scripts/plot_comparison.py DUMP [--oracle] [--gamma] [-o]`: rho, u,
      P, eps vs x, cells as points, oracle as a line. On Sod it shows the
      expected first-order smearing and the eps overshoot at the contact
- Failure policy (roadmap gap) is unchanged: a failed step stops the run
  with exit status 1 and no dump

## Task 7 — Noh through the driver — ✅ DONE
Files: `scripts/gen_oracle_data.py`, new `tests/oracle_data/noh.json`, new
`decks/noh.json`, `tests/unit/test_driver.cpp`, `scripts/plot_comparison.py`.
- [x] Oracle: planar Noh from ExactPack's `PlanarNoh` (gamma = 5/3, rho0 = 1,
      u0 = -1, t = 0.6) in `gen_oracle_data.py`, written without
      regenerating `sod.json` (`gen_oracle_data.py [case ...]`). `PlanarNoh`
      takes only gamma (rho0, u0 are fixed defaults, asserted), and its
      pressure formula hard-codes gamma = 5/3. `noh.json` also stores gamma,
      eps and the shock position (`jumps`)
- [x] `decks/noh.json`: 100x1x1 cubic cells of [0,1]x[0,0.01]x[0,0.01], cold
      inflow, wall at x = 0, outflow at x = 1, `dt_initial` = 1e-4
- [x] Acceptance test running `hydro_run` on it: plateau rho and eps within
      1% of 4 and 1/2, untouched inflow ahead of the shock, total energy
      conserved to 1e-12, L1 density error vs `noh.json` 0.0194 in 856 steps
      (bound 0.021). Comparisons no longer interpolate the oracle across a
      listed jump: plain interpolation over the 0.005 sample spacing gave
      0.0219, because cells 0.0025 wide next to the shock got invented
      intermediate "exact" values. The run-and-compare code of the Sod test
      moved into shared helpers (Sod unchanged at 0.0195)
- [x] `plot_comparison.py` handles Noh: exact eps from the oracle (or its
      gamma) rather than the Sod default gamma = 1.4, jumps drawn as
      vertical steps, x axis limited to the mesh's current extent. The Noh
      plot shows the classic wall heating (eps 0.80, rho 2.51 at the wall)
      and a shock ~3 cells wide

## Task 8 — Saltzman piston — ✅ DONE (v0.1 gate met)
Files: `src/bc/bc.{hpp,cpp}`, `src/mesh/mesh.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`,
`src/app/driver.{hpp,cpp}`, `scripts/gen_oracle_data.py`, new
`tests/oracle_data/saltzman.json`, new `decks/saltzman.json`,
`tests/unit/test_{bc,mesh,hydro,driver}.cpp`. Flagged: `src/hydro/hydro.{hpp,cpp}`
(piston walls in the Newton initial guess; underflow guard, below).
- [x] Moving-piston BC: `BoundaryType::Piston`, a wall moving with velocity
      u_w, `V_p . n = u_w . n`, tangential motion free. `BoundarySet` is now
      an array of `bc::Boundary {type, velocity}`, implicitly constructible
      from a `BoundaryType`, so existing `{kOut, kSym, ...}` initializers are
      unchanged. `bc::wall_constraints()` gives each node's orthonormal wall
      normals plus the prescribed normal part of V_p (Gram-Schmidt carries
      the values); `nodal_velocities` adds it to the initial guess and the
      Newton steps stay tangent, so `solve_nodal_velocity` is unchanged.
      Tests: prescribed part on a slab; piston meeting a wall at 63 degrees;
      one step of a piston into cold gas gives the exact post-shock pressure
      4/3 (P = rho Gamma s^2) and the matching work
- [x] Skewed initial mesh: `mesh::apply_saltzman_skew()`, x += (y_max - y)
      sin(pi (x - x_min) / L); deck key `mesh.perturbation: "saltzman"`.
      Test: node positions of the standard 100x10 mesh, positive cell areas
      summing to the domain
- [x] Oracle: planar Noh in the piston frame (ExactPack has no gas piston;
      its `ep_piston` is elastic-plastic), shifted back: shock at x = 0.8,
      piston at 0.6 at t = 0.6. Sampled on [0.6, 1] only
- [x] Deck + acceptance test through `hydro_run` (100x10x1, standard
      Saltzman setup to t = 0.6): no tangling, 1052 steps. Shock in every
      row within x = 0.789-0.811 (tilted along the initial skew, as for
      first-order schemes), plateau rho 3.87-4.22 per cell with mass-weighted
      means rho 4.009, u 0.998, eps 0.504, an overshoot (4.75) where the
      shock meets the top wall, energy -1.2% from the exact piston work, gas
      ahead untouched, L1 density error 0.0454 (bound 0.05)
- [x] Found on the way, in the nodal solver: on the skewed mesh, cold gas
      ahead of the shock carries velocity precursors that decay to
      subnormal values (1e-315 and below). Their Jacobian's 1e-8 tr(J)
      regularization underflowed to zero and the elimination gave 0/0, NaN
      velocities at step 12. Nodes whose trace is below DBL_MIN / 1e-8 now
      count as singular and keep their V_p (an underflow guard, not a
      physical scale). Test: 3 cold cells moving at 1, 1e-320, 0, red without
      the guard. The numerical failure policy (`roadmap.md`) was not forced:
      nothing tangled
- Cost: the test takes ~2 min 20 s in the default Debug build (11 s
  optimized, bit-identical), so it dominates the suite

# v0.2 — second-order extension (paper Sec. 2.3)

The paper gives the gradients (Eq. 6), the SP-V limiter (Eq. 7) and
Barth-Jespersen (Eq. 8), and defers the rest to ref. [30] (Georges' PhD
thesis, Bordeaux 2016, in French, not in `docs/`). Task 9 settles what the
paper leaves open before any code depends on it, as Task 4b did for the
impedance. Every task keeps the first-order path working and selectable:
`order = 1` must reproduce today's results exactly, which is the regression
check for every v0.2 task.

## Task 9 — Decide the unspecified parts of the second-order scheme — ✅ DONE
Files: `docs/decisions.md` ("Second-order extension (v0.2)"), this backlog,
`docs/roadmap.md` (gate). No code.
- [x] Ref. [30] found open access (HAL tel-01376682), kept locally as
      `docs/GEORGES_GABRIEL_2016.pdf` (excluded from git like the paper).
      Its Chapter 2 (English) settles most of the open points
- [x] Time integration: the thesis's predictor-corrector (Sec. 2.6.1); GRP
      deferred
- [x] Eq. 6's nodal values: from a first-order solve at each stage (our
      choice; the thesis says only that the gradients "depend on the first
      order solver")
- [x] Reconstruction in the solver: thesis Eqs. 2.43-2.44; cell rho, a; our
      choice: reconstructed V in the two-shock jump too
- [x] x_c = node average (thesis Eq. 2.3)
- [x] Limiter edge cases: `V_c = 0` falls back to the pressure-gradient
      direction, then e_x; no ghost cells in the stencil
- [x] Timestep: unchanged
- [x] **v0.2 gate wording**, agreed with Luca 2026-10-25 and now in
      `roadmap.md`. The old "same tests, 3 resolutions, correct convergence
      order" can't be met: on solutions with shocks every scheme converges
      at order <= 1, and second order shows as a smaller error constant
      there, not a higher rate. New gate: Sod/Noh/Saltzman at 3 resolutions
      with second-order errors below first-order ones and the observed
      rates documented, plus order ~2 on one smooth problem (Task 14)
- [x] Smooth test problem: the Taylor-Green vortex, with the thesis's Table
      3.1(b) as reference numbers

## Task 10 — Unlimited cell gradients (Eq. 6) — ✅ DONE
Files: `src/hydro/` (new `gradients.{hpp,cpp}` or added to `hydro`),
`tests/unit/test_gradients.cpp`, the test CMakeLists.
- [x] `cell_centers()`: x_c = mean of the cell's nodes
- [x] `cell_gradients()`: (grad P)_c = 1/V_c sum_p sum_f S_pf P_cfp n_pf
      and (grad V)_c = 1/V_c sum_p sum_f S_pf V_p (x) n_pf (a 3x3 tensor),
      from given nodal values; plus a helper giving the P_cfp of a
      first-order solve (Eq. 3 at the solved V_p)
- [x] Tests: a constant field gives zero gradient (closure); a linear field
      sampled at the nodes gives its exact gradient on the distorted test
      mesh (thesis Appendix A.2); hand-computed values on a single box cell

## Task 11 — Barth-Jespersen and the SP-V limiter (Eqs. 7-8) — ✅ DONE
Files: `src/hydro/` (limiter), `tests/unit/test_limiter.cpp`.
- [x] `barth_jespersen(controls, extrapolated, reference)` (Eq. 8; the
      preprint's `max(., 1)` in the `b_j < d` branch is a typo for `min`)
- [x] chi_c(P): controls = P of the cells sharing a node with c (C(P(c)),
      c included), extrapolated to c's own nodes
- [x] chi_c(V): the same on velocities projected onto V_c / |V_c|; for
      V_c = 0 onto (grad P)_c / |(grad P)_c|, else e_x
- [x] Tests: Eq. 8 by hand (above, below, inside the bounds); a linear
      field away from boundaries gives chi = 1; a cell at a local extremum
      gives chi = 0; on a slab with a 1D field every cell of a column gets
      the same chi (1D symmetry, the property the paper wants); the V_c = 0
      fallback

## Task 12 — Second-order nodal solve and corner forces — ✅ DONE
Files: `src/hydro/hydro.{hpp,cpp}`, `tests/unit/test_hydro.cpp`. Flagged:
`src/hydro/gradients.{hpp,cpp}` (`reconstructed_corners` needs
`CellGradients` and `cell_centers`, and `gradients.hpp` includes `hydro.hpp`).
- [x] `CornerState`: P~_c(x_p), V~_c(x_p) per cell and local corner;
      `first_order_corners()` (P_c, V_c) and `reconstructed_corners(s,
      thermo, gradients, chi_P, chi_V)` (thesis Eq. 2.1, limited).
      Overloads of `corner_impedances`, `assemble_nodal_system`,
      `nodal_velocities`, `nodal_pressures` and `corner_forces` take one and
      use it in B (thesis Eq. 2.43), in the two-shock jump (against
      V~_c(x_p)), in the Newton initial guess and flux scale, and in Eq. 3 /
      the corner forces (thesis Eq. 2.44). The old signatures are the
      first-order case and delegate. Outflow boundaries keep P* = P_c
      (`decisions.md`)
- [x] Tests: reconstruction by hand on a box cell, zero factors/gradients
      give `first_order_corners` exactly; P_cfp = P~_c(x_p) and Z = rho a
      when V_p = V~_c(x_p); first-order corners reproduce V_p, Z, P_cfp and
      the forces bit for bit (and nonzero ones change V_p); a uniform warm
      flow through the full limited stage keeps V_p = V_c; a closed box
      conserves mass, volume and energy to 1e-13 over 50 forward-Euler steps,
      with unlimited arbitrary and with limited corner values, and the
      corner forces balance at every node
- [x] Sod, Noh and Saltzman dumps through `hydro_run` byte-identical to
      before the task
- Known limitation, left as is (agreed with Luca 2026-10-25, to keep
  `order = 1` exact): a gas that is cold *and* uniform everywhere fails the
  second-order Newton. SP-V limits velocity only along V_c, so round-off
  (1e-16) differences in V~_c(x_p) pass through; the two-shock residual and
  the global flux scale it is judged against are then both ~1e-33, a
  degenerate root where Newton only halves its step. Adding rho_c |V~|^2
  to the flux scale fixes it but changes first-order Sod at round-off
  (<= 2e-13). Noh and Saltzman have a shock from the first step that sets
  the scale; revisit if a real deck hits it

## Task 13 — Predictor-corrector step and the scheme option — ✅ DONE
Files: new `src/hydro/scheme.{hpp,cpp}`, `src/hydro/CMakeLists.txt`,
`src/io/deck.{hpp,cpp}`, `src/app/driver.{hpp,cpp}`, `docs/deck_format.md`,
`tests/unit/test_{hydro,driver,limiter}.cpp`. Flagged:
`src/hydro/limiter.{hpp,cpp}` (round-off V_c in SP-V, below), `README.md`.
- [x] `second_order_fluxes(s, bcs, eos, limiter)`: one stage (first-order
      solve, gradients, SP-V or none, second-order solve, corner forces at
      the converged V_p). `predictor_corrector_step(s, bcs, eos, dt,
      limiter)`: thesis Eqs. 2.45-2.49, the corrector applying each stage's
      fluxes and V_p over dt / 2 from s^n; returns the mean V_p for the
      volume criterion. `scheme_step(..., Scheme{order, limiter})`
      dispatches; order 1 is `lagrangian_step`. dt once per step, before
      the predictor
- [x] Deck block `scheme`: `order` (1 or 2, default 1) and `limiter`
      (`"sp-v"`, default, or `"none"`), in `docs/deck_format.md`
- [x] Tests: `scheme_step` at order 1 is `lagrangian_step` bit for bit;
      the step equals the two stages composed by hand (red when the
      corrector uses only one stage); a closed box conserves mass, energy
      and volume to 1e-13 over 50 steps with both limiters, and its
      momentum changes by exactly the wall nodes' impulse; warm uniform flow
      stays uniform and the mesh translates; deck parsing and 5 rejections;
      Sod at order 2 through `hydro_run` stays exactly 1D (transverse
      velocity < 1e-12, all 4 cells of a column equal to 1e-12), 212 steps,
      L1 density error 0.0072 (first order 0.0195, bound 0.008)
- [x] Sod, Noh and Saltzman dumps at order 1 byte-identical to before
- Found on the way, fixed (flagged, `decisions.md`): Sod at order 2 was
  *not* 1D at first, columns 1.4e-4 apart in density. SP-V's "V_c = 0
  exactly" fallback is decided by round-off: at rest ahead of a wave one
  mirror cell has V_c = 0 and projects on grad P (chi_V = 0, correct), the
  other has a 1e-17 V_c and projects on its arbitrary direction (chi_V
  ~1). V_c now counts as zero below 1e-8 of the largest |V_c'| over
  C(P(c)). Test: a 1e-17 V_c falls back like V_c = 0 (red before). Each
  limiter alone, or none, had stayed 1D
- Measured, not tested (Task 15 material): Noh at order 2, 999 steps, L1
  0.0156 (first order 0.0194), plateau peak rho 4.81 vs 4.19 at first order.
  Cost ~4.5x first order (Sod 3.5 s vs 0.74 s optimized)

## Task 14 — Smooth convergence: the Taylor-Green vortex — ✅ DONE
Files: `src/hydro/scheme.{hpp,cpp}` (energy source), `src/io/deck.{hpp,cpp}`,
`src/app/driver.{hpp,cpp}`, new `decks/taylor_green.json`, new
`scripts/taylor_green_convergence.py`, `tests/unit/test_{hydro,driver}.cpp`,
`docs/{decisions,deck_format,vv_catalog}.md`, `README.md`.
- [x] Prescribed energy source: `EnergySource` (power per unit volume
      S(x)), `source_power` (V_c S(x_c)) and `apply_source`; an optional
      argument of `scheme_step`, `predictor_corrector_step` and
      `second_order_fluxes`, entering each stage like the fluxes (thesis
      Appendix B only adapts GRP; our choice, `decisions.md`). Order 1:
      forward Euler at t^n. Deck: `"source": "taylor_green"` (thesis Eq. 3.6)
- [x] Taylor-Green setup: `initial.taylor_green` {density, c1, c2}
      (default 1, 1, 1) in place of background/regions;
      `taylor_green_{velocity,pressure,source}` in the driver;
      `decks/taylor_green.json` (gamma 1.4, symmetry walls, [0,1]^3 at
      20x20x1, t = 0.5, order 2 unlimited)
- [x] Pressure errors (thesis Eq. 3.7) at order 2, unlimited, against Table
      3.1(b) (whose 20x20 E_L1 "2.11e-3" is a typo for 2.11e-2):

      | Mesh | E_L1 | O_L1 | E_L2 | O_L2 | thesis E_L1 / E_L2 |
      |---|---|---|---|---|---|
      | 10x10 | 2.81e-2 | - | 3.98e-2 | - | 3.72e-2 / 4.96e-2 |
      | 20x20 | 2.03e-2 | 0.47 | 2.28e-2 | 0.80 | 2.11e-2 / 2.37e-2 |
      | 40x40 | 8.08e-3 | 1.33 | 9.44e-3 | 1.27 | 8.29e-3 / 9.61e-3 |
      | 80x80 | 2.31e-3 | 1.81 | 2.76e-3 | 1.77 | 2.39e-3 / 2.83e-3 |
      | 160x160 | 5.98e-4 | 1.95 | 7.23e-4 | 1.93 | 6.21e-4 / 7.45e-4 |

      Thesis orders at 160x160: 1.94 / 1.92. 320x320 not run (160x160
      took 78 min optimized on a shared machine; 18 min alone, Task 18)

      Order 1: E_L1 1.37e-1, 9.09e-2, 5.29e-2, 2.86e-2 (orders 0.59, 0.78,
      0.89)
- [x] ctest `hydro_run: Taylor-Green vortex converges at order ~2`: 10x10,
      20x20, 40x40 at both orders, in-process; errors decrease, order 2
      below order 1 everywhere, the order-2 rate rises (> 1.2 at 40x40,
      0.3 above order 1's), order 1's in [0.6, 1.2], order 2 within a factor
      1.5 of the thesis. ~26 s optimized. Red without the source: the 40x40
      error grows (rate -0.9). The full table is
      `scripts/taylor_green_convergence.py`, on demand (80x80 ~3 min,
      160x160 18 min, Task 18)
- [x] Unit tests: a uniform source heats a gas at rest uniformly (both
      orders); in a closed box the total energy changes by dt sum V_c S(x_c)
      at order 1 and by the mean over the two stages' geometries at order 2
      (the stages differ by 1.5e-5 relative, the check is 1e-10); an empty
      source is bit for bit the step without one; the Taylor-Green fields
      solve steady Euler with the source (central differences, Appendix B);
      the initial state; deck parsing and 5 rejections
- [x] Sod, Noh and Saltzman dumps byte-identical to before the task

## Task 15 — v0.2 acceptance: Sod, Noh, Saltzman at 3 resolutions — ✅ DONE
Files: new `decks/convergence/{sod,noh,saltzman}_{50,100,200}.json`, new
`scripts/convergence.py`, new `docs/figures/convergence_v0.2.png`,
`tests/unit/test_{driver,hydro}.cpp`, `docs/{vv_catalog,decisions,roadmap}.md`,
`README.md`. Flagged: `src/hydro/hydro.{hpp,cpp}` (the negative-eps
tolerance, below; the task named the fix but not the file).
- [x] Decks at 50/100/200 cells along the flow: Sod n×2×2 and Noh n×1×1
      with cubic cells, Saltzman n×(n/10)×1 with z = 1/n; the 100 members
      equal `decks/{sod,noh,saltzman}.json` but for the output block. The
      order is set by the script or test, not the deck
- [x] `scripts/convergence.py`: runs the families in parallel at both
      orders, L1 density error against exact solutions evaluated in the
      script (exact Riemann solver for Sod, closed form for Noh and
      Saltzman; they match `tests/oracle_data/` to 2e-13,
      `--check-oracles`), rates, the gate check (exit 1 on failure),
      `--plot`, `--markdown`. Not yet `make_report.py`: it has no report
      output beyond the table and the PNG
- [x] Gate passes: order 2 below order 1 at every resolution of all three.
      Rates and the figure in `vv_catalog.md`. L1 at 200 cells, order 1 /
      order 2: Sod 1.24e-2 / 3.53e-3, Noh 9.62e-3 / 7.91e-3, Saltzman
      2.19e-2 / 1.56e-2. Rates ~1 on Noh and Saltzman at both orders; Sod
      0.63 / 0.96 (the contact)
- [x] ctest: `v0.2 gate: Sod` and `Noh` at 50/100/200, `Saltzman` at 50×5,
      both orders, in-process, with the oracle interpolation of the older
      tests (~50 s, ~60 s and ~30 s in parallel; the suite now takes about
      a minute). Saltzman 100×10 and 200×20 at order 2 (1 and 8 min) are
      script-only
- [x] Saltzman at order 2 (failed at step 537 since Task 13): the
      negative-eps tolerance in `cell_thermo` is now 1e-13 of the larger
      of the cell's kinetic energy and the mesh's largest |E_c|, so the
      round-off a cold cell picks up from the shocked flow's energy fluxes
      (-2.1e-14) is clamped. It only widens the tolerance, so a run that
      did not throw before is unchanged: order-1 Sod, Noh and Saltzman
      dumps byte-identical. Unit test, red before: eps = -2e-14 in a cold
      cell at rest is clamped next to a cell with E = 1, throws when no
      cell has energy, and -1e-10 always throws. Saltzman 100×10 at order
      2: 1121 steps, L1 3.10e-2 (first order 4.54e-2)
- [x] Noh order-2 overshoot (peak rho 4.81) checked: it is in the 2nd-3rd
      cells from the wall, the start-up/wall-heating error (cell 1 has rho
      2.50, eps 0.80, as at first order); beyond x = 0.02 the plateau is
      within 0.6% of 4 (first order: 1.6%), the shock is two cells wide
      with no oscillation train. SP-V does not show the thesis's SP
      failure on Noh, so the MM limiter is not needed. Saltzman at order 2
      did not tangle at any resolution; the numerical failure policy stays
      undecided
- [x] Not done here (optional): the `--probe cell_id` flag; nothing in
      this task needed it. Done in Task 17

# v0.3 — Sedov, Kidder, Guderley, LeBlanc (paper Sec. 6.4, thesis Ch. 3)

Gate (`roadmap.md`): "all pass, convergence documented". As in v0.2, each
problem runs at 3 resolutions at both orders through
`scripts/convergence.py`, and Task 16 turns "pass" into a bar per problem.

Scope, proposed here and settled in Task 16: the **cylindrical** versions
in 2D (thin slab, one cell in z), the DoD's "2D at 3+ resolutions". The
thesis runs Sedov on a 3D cube and Kidder on an eighth of a spherical
shell; spherical and genuinely 3D runs belong to v0.5 (DoD item 2), and at
today's cost (Taylor-Green 160x160 at order 2: 18 min, Task 18) a 3D cube at 3
resolutions would take hours. Every task keeps the v0.2 decks' results
exactly (`order = 1` and `order = 2` dumps of Sod, Noh, Saltzman and
Taylor-Green byte-identical), unless a task says otherwise and why.

Every problem task also delivers a **profile overlay** (asked by Luca,
2026-11-24): the computed cells over the exact solution, both orders at
the finest resolution, committed to `docs/figures/` and shown in
`vv_catalog.md`. 1D problems against x, as `scripts/plot_comparison.py`
does today; radial problems as the thesis's scatter plots, every cell's
density against its radius over the exact radial profile, which shows
the symmetry spread too. Where the thesis or the paper has a comparable
figure, the published curve goes on the same axes. Those exist only as
images, so they are digitized (e.g. WebPlotDigitizer), the points kept in
`tests/oracle_data/digitized/` with the source figure and a note that
they are approximate, and drawn as a separate, labeled series, never used
in a gate. Candidates: thesis Figs. 3.13-3.15 (Sedov, but in 3D), 3.17c
and 3.19c (Kidder, 3D), the paper's Fig. 29 (spherical Sedov). None is the
same 2D problem, so they are qualitative comparisons only.

## Task 16 — Decide the v0.3 setups — ✅ DONE (gate wording pending Luca)
Files: `docs/decisions.md` (new "v0.3 test problems" entry), this backlog,
`docs/roadmap.md` (proposed gate). No code. Read: thesis Secs. 3.5-3.6,
paper Sec. 6.4 (spherical Sedov on an eighth-sphere AMR mesh, so v0.4/v0.5
parity, not v0.3), ExactPack's `sedov`, `guderley`, `riemann`. Not read:
Maire et al. 2007 (the thesis's [93]), not available here; the 2D Kidder
constants were derived instead (below).
- [x] Per problem: geometry, domain, constants, final time, boundaries,
      mesh and reference, all in `decisions.md`. Corrections to the
      proposals here:
  - *LeBlanc*: constants as proposed, checked: ExactPack and
    `sod_exact` agree to 1e-11; contact at 6.731, shock at 7.975, rho =
    4e-3 and eps = 0.1933 behind it, at t = 6
  - *Sedov*: ExactPack's E0 = 0.311357 puts the shock at r = **0.75**,
    not 1, at t = 1. For r = 1 the quarter plane needs **E = 0.246019 per
    unit length** (alpha / 4, alpha = 0.984074). Cartesian, not polar
  - *Kidder*: **gamma = 2** in 2D (derived: h'' h^(d(gamma-1)+1) must be
    constant, so gamma = 1 + 2/d), t_foc = 0.217945, tau_1 = 0.188746
    (h = 1/2). The same formula at gamma = 5/3 gives the thesis's 3D
    t_foc, 0.254345
  - *Guderley*: gamma = 1.4, ExactPack covers cylindrical (lambda =
    1.197141); Caramana-Whalen time, shock at r = 1 at t = 0, collapse at
    t = 0.750024. Start at t = 0 from the exact profile, polar mesh r in
    [0, 2] with degenerate axis cells, outflow at r = 2, compared on r <=
    1 at t = 0.6 and t = 0.9
- [x] Mesh: Cartesian for LeBlanc and Sedov, polar for Kidder and
      Guderley; theta in degrees in the deck; curved boundaries only as
      pressure boundaries, walls only on planes
- [x] Error metric: radial L1 of density per unit length of slab, at the
      node-average radius; Kidder also the radii and the entropy; symmetry
      as the density spread per radial bin
- [x] Oracles: Sedov and Guderley from `gen_oracle_data.py` (Guderley takes
      ~1 min per time level in ExactPack, so a table is required); LeBlanc
      and Kidder in closed form, in place
- [ ] Gate wording: **proposed** in `roadmap.md` ("v0.3 gate"), not yet
      agreed with Luca. Tasks 19-24 can proceed; the bounds are final once
      agreed, and are not to be changed after seeing results
- [ ] Resolutions, provisional until Task 18 measures the cost: LeBlanc
      225/450/900 x 1 x 1; Sedov 30/60/120 squared; Kidder n_r x n_theta =
      10x40, 20x80, 40x160; Guderley 50x20, 100x40, 200x80 (r in [0, 2]).
      Budget: the finest order-2 run of each family within ~15 min alone,
      optimized; ctest runs the cheap resolutions only (each test <~60 s)
- [x] Known risks recorded in `decisions.md`: SP limiter on Sedov (node
      crossing, bowtie hourglass) and Kidder (inner-face oscillations at
      second order), Kidder's mesh-defect growth, LeBlanc's eps overshoot
      and cold right state, and the zero-area faces of the polar axis cells
      (`src/bc/bc.cpp` normalizes face normals unguarded)

## Task 17 — `--probe` debug flag — ✅ DONE
Files: `src/app/{main,driver}.{hpp,cpp}`, `docs/deck_format.md`,
`tests/unit/test_driver.cpp`. The `roadmap.md` design gap. Also changed,
outside the list: `src/app/CMakeLists.txt` (`app` links nlohmann_json for
the lines), `README.md` and the `roadmap.md` gap entry.
- [x] `hydro_run deck.json [dump.json] --probe cell_id` (repeatable) and
      `--probe-node node_id`, to `--probe-out PATH` or stderr, as JSON
      lines: per probed cell (step, t, dt, centroid, V, m, rho, velocity,
      P, eps, a), then per probed node (position and the step's V_p), at
      step 0 and after every step. `app::Probes` in `driver.hpp`, keys in
      `deck_format.md` ("Probes")
- [x] Tests: the probed values equal the dump's at the last step, exactly;
      the dump is byte-identical with and without probes; an id outside the
      mesh fails the run before the first step, a non-id is a usage error.
      The v0.2 decks' dumps (Sod, Noh, Saltzman, Taylor-Green, both
      orders) are byte-identical to the previous build's, with and without
      probes

## Task 18 — Cost scaling check — ✅ DONE
Files: none required (a report in `NOTES.md` and this backlog); any fix
goes to its own task. Measured in Task 14: Taylor-Green at order 2, 40x40
-> 80x80 cost 8.3x (4x cells, 2x steps: expected 8x), 80x80 -> 160x160
cost 24x. Part of that run shared the machine, so measure again first.
Also changed: the "78 min" in Task 14, the v0.3 scope note and
`scripts/taylor_green_convergence.py`'s docstring.
- [x] Time one step (both orders) at 40x40, 80x80, 160x160 and 320x320
      Taylor-Green, and the parts of it (geometry, thermo, nodal solves and
      Newton iteration counts, gradients, limiter, corner forces): is any
      part superlinear in the number of cells, or does Newton take more
      iterations on finer meshes? **No** (`NOTES.md`, "Task 18"). Per 4x
      cells an order-2 step costs 4.15x, 4.15x, 4.4x (59 ms, 243 ms,
      1.01 s, 4.4 s); the 320x320 excess is cache misses in the memory-bound
      parts. Newton takes 4 evaluations per solve at every mesh and over
      the whole run. Full runs alone: 19 s, 169 s, 18 min (80 -> 160 is
      6.5x); the 78 min was the shared machine. The steps double per
      refinement: CFL binds at the corner stagnation cells, squeezed by
      exp(-pi t) on every mesh. The nodal solves are ~85% of a step.
      Cost model: ~40 us per cell-step at order 2, ~13 us at order 1
- [x] If something is superlinear, a follow-up task to fix it, with results
      bit-identical. Not a general optimization pass. Nothing is: no
      follow-up

## Task 19 — LeBlanc shock tube — ✅ DONE (shock position fails the proposed gate)
Files: `decks/leblanc.json` and `decks/convergence/leblanc_*.json`,
`scripts/gen_oracle_data.py` (+ `tests/oracle_data/leblanc.json`) or an
exact solver in `scripts/convergence.py`, `tests/unit/test_driver.cpp`,
`docs/vv_catalog.md`. No new physics: the first v0.3 problem because it
only needs a deck. Both of the exact-solution options were taken (the
C++ test needs the oracle file). Also changed: `scripts/plot_comparison.py`
(`--log`, `--xlim`), `README.md`, `docs/deck_format.md`, `decisions.md`.
- [x] Decks at the Task 16 resolutions (cubic slab cells), both orders run
      by the script. `decks/leblanc.json` is the 225-cell one
- [x] Exact solution (ExactPack `riemann`), checked against an independent
      evaluation; `convergence.py` family `leblanc` (sizes 225/450/900 by
      default). ExactPack's `IGEOS_Solver` in `tests/oracle_data/leblanc.json`
      (every 0.005, jumps from its star state) and `sod_exact` with the
      LeBlanc states agree to 1.1e-11 (`--check-oracles`)
- [x] Tests: runs to t = 6 at both orders; shock position and the plateau
      density within Task 16's bounds; the gate on the cheap resolutions.
      ctest (`hydro_run: LeBlanc shock tube at both orders`, ~30 s) runs
      225 cells at both orders: mass and energy conserved, flow 1D, no eps
      below the initial 1e-7, the gas ahead untouched, shock and plateau at
      their measured values, order 2's L1 below order 1's. Task 16's
      shock bound applies at 900 cells, in `convergence.py`, and **fails**:
      shock at 8.383 (order 1) and 8.311 (order 2), not within 0.1 of
      7.975 (8.398 at 1800 cells, order 1). Gate items 1-3 pass (L1 order
      1 8.86e-2, 6.73e-2, 4.53e-2; order 2 4.13e-2, 3.18e-2, 1.87e-2)
- [x] Risks: the 1e9 pressure ratio and the cold right state (the
      negative-eps tolerance, the Newton flux scale, SP-V near zero
      velocity); the contact's eps overshoot. Report, don't tune. None of
      the robustness risks was hit; the eps overshoot is there (0.242 and
      0.225 at 900 cells, exact 0.1933). The shocked gas is overdriven (u
      0.67-0.69 at 900 cells, order 1, exact 0.622), converging slowly;
      the few heavy cells behind the contact are the likely cause
      (`vv_catalog.md`, "LeBlanc")
- [x] Profile overlay: rho, u, P, eps against x over the exact solution,
      both orders at 900 cells (log scale for rho and P):
      `docs/figures/profiles_leblanc_900.png`

## Task 19b — LeBlanc shock position — ✅ DONE (understood; gate decision open)
Files: `scripts/leblanc_1d.py` (new), `docs/vv_catalog.md` ("Why the shock
is ahead"), `docs/NOTES.md`, this backlog, `roadmap.md`. No change to the
scheme.
- [x] Is the 0.34-0.41 offset at 900 cells a defect? **No.** An
      independent 1D model of the order-1 step (`leblanc_1d.py`) puts the
      shock where hydro_run does to 2e-4, and on uniform meshes converges:
      +0.42 at 1800 cells, +0.32, +0.21, +0.13 at 3600, 7200, 14400
- [x] Cause: start-up entropy in the few heavy cells at the contact (the
      first one expands against a near-vacuum and ends with 5.3x the
      isentropic entropy at 900 cells). They are the whole heavy plateau,
      so the contact pressure is 6.2e-4 instead of 5.16e-4. Refining the
      light gas changes nothing; refining only [2.95, 3] fixes it (+0.035
      at x64 on 1215 cells, +0.007 at x256). The exact Riemann solver is
      worse (+0.84 at 450), so not the two-shock approximation
- [x] **Decision** (Luca, 2026-11-26): **(c)**. Task 19c builds it. The
      options were:
  - (a) Keep the uniform 225/450/900 meshes and replace the shock bound
        with what they can meet (e.g. the shock error falls from 450 to
        900, or a bound of 0.5), with the 1D model's convergence as the
        evidence
  - (b) Refine the heavy layer at the contact: a graded-mesh deck key
        (e.g. `mesh.x_segments`, cells per segment), decks n = 225/450/900
        with [2.95, 3] refined x64. The 1D model gives +0.035 at 900
        (1215 cells, ~7600 steps: ~2.5 min at order 1, maybe ~10 min at
        order 2 in hydro_run) and the 0.1 bound would hold as written.
        Its own task (mesh + deck + tests), before LeBlanc's gate run
  - (c) Both: (b) for the gate, the uniform family kept as the reported
        literature-style setup

## Task 19c — LeBlanc with a refined layer at the contact — ✅ DONE (gate met)
Decided in Task 19b, option (c): the gate runs on meshes with the heavy
gas next to the contact refined; the uniform family stays, reported, not
gated. Files: `src/mesh/mesh.{hpp,cpp}` (if the structured mesh needs
non-uniform x), `src/io/deck.{hpp,cpp}`, `docs/deck_format.md`,
`decks/convergence/leblanc_layer_*.json`, `scripts/convergence.py`,
`tests/unit/test_{mesh,driver}.cpp`, `docs/{vv_catalog,roadmap}.md`.
Also changed: `README.md`, `decisions.md`, the figure.
- [x] A graded-mesh deck key, `mesh.x_segments: [[x0, x1, n], ...]`
      (uniform cells per segment, contiguous, covering [min, max] in x),
      filling a new `StructuredMeshSpec::x_nodes`. Tests: node positions
      and connectivity, cell masses by region, the rejections, a state at
      rest stays at rest (cells 0.01 to 0.24 wide, walls). Decks without
      the key: the generator's path is unchanged and the Sod, Noh and
      LeBlanc dumps are byte-identical to the previous build's. A deck
      with one segment over the box gives the uniform nodes to 1e-15, not
      bit for bit (segment ends are exact as written). The thin-slab guard
      uses the smallest x cell; the timestep's length is min(dx, slab
      width) on a slab, as it should be
- [x] Decks: base n = 225/450/900 (slab width 9/n), **[2.96, 3]** refined
      x64 (288/576/1152 cells): [2.95, 3] does not fit the 225 mesh. The
      1D model gives +0.051/+0.035/+0.031; hydro_run's order-1 runs match
      it exactly (same steps, shocks to 1e-4)
- [x] `convergence.py`: family `leblanc_layer`, gated; `leblanc`
      (uniform) reported, not gated; `--keep-dumps DIR`
- [x] Tests: `v0.3 gate: LeBlanc with a refined layer, 225 base` at both
      orders (~45 s alone; shared helper with the uniform ctest, which
      stays)
- [x] Order 2 on the layered mesh: shock +0.021, +0.021, +0.013; L1
      1.27e-2, 5.73e-3, 2.12e-3 (rates 1.15, 1.44), 5-13 times below
      order 1. **The gate passes** (`vv_catalog.md`, "Gated: a refined
      layer at the contact")
- [x] Profile overlay: `docs/figures/profiles_leblanc_layer_900.png`

## Task 20 — Polar mesh mapping — ✅ DONE
Files: `src/mesh/mesh.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`,
`src/app/driver.cpp` (if the mapping needs it), `docs/deck_format.md`,
`tests/unit/test_{mesh,bc,driver}.cpp`. Also changed: `src/bc/bc.{hpp,cpp}`
(named in the third item), `tests/unit/test_hydro.cpp` (the axis cells'
face vectors), `README.md`, `decisions.md`. The driver needed nothing.
- [x] `mesh.mapping: "polar"`: the structured mesh's x range is r, its y
      range is theta (degrees, Task 16), z unchanged; nodes at
      (r cos theta, r sin theta, z). Sides keep their tags (x_min = inner
      surface, x_max = outer, y_min/y_max the two radial planes).
      `StructuredMeshSpec::mapping`; theta spans at most 180 degrees, each
      cell less than 180, r >= 0. cos/sin exact at multiples of 90 and
      mirrored about 45 (theta = 30 and 60 swap x and y bit for bit). The
      thin-slab guard measures theta cells as arcs at the innermost ring.
      Cartesian dumps (Sod, Noh, Saltzman, LeBlanc, LeBlanc layer 225,
      Taylor-Green) byte-identical to the previous build's
- [x] Tests: total volume = the annular sector's polygonal approximation
      (to 1e-15), face vectors close per cell (GCL), wall normals on the
      theta = 0 and 90 planes are exactly (0, -1, 0) and (-1, 0, 0), a
      uniform state at rest stays at rest with walls and outflow (both
      orders, velocities below 1e-14)
- [x] r_min = 0 (Guderley): the axis nodes are **one node per level**
      (separate copies would neither be pinned nor have a regular M_p), the
      axis cells triangular prisms, their x_min faces of zero area.
      `wall_constraints` skips zero-area faces (the nodal solver already
      did). The axis node is pinned by the two walls and stays at r = 0.
      Tests: node numbering and merged corners, zero area exactly on the
      axis faces only, no NaN in the wall constraints, corner vectors of
      the prisms (closure, dV/dx_p), volumes positive, a uniform state at
      rest stays at rest at both orders. No Cartesian fallback needed
      (`decisions.md`)

## Task 21 — Prescribed time-dependent pressure boundary — ✅ DONE
Files: `src/bc/bc.{hpp,cpp}`, `src/hydro/{hydro,scheme}.{hpp,cpp}`,
`src/app/driver.cpp`, `src/io/deck.{hpp,cpp}`, `docs/deck_format.md`,
tests. Also changed: `README.md`, `decisions.md`. `hydro.cpp` and
`deck.hpp` needed nothing (`hydro.hpp` only comments).
- [x] `BoundaryType::Pressure`: P* a constant (`bc::pressure_boundary(p)`)
      or a law (`pressure_boundary(PressureLaw)`, `bc::kidder_pressure(p0,
      t_focus, gamma)`, Eqs. 3.13-3.14, throwing at t >= t_focus), where
      outflow has P* = P_c; not a wall. Deck: `{"type": "pressure",
      "value": P}` or `{"type": "pressure", "law": "kidder", "p0": ..,
      "t_focus": ..}`, gamma from `eos`. Time: `bc::at_time(bcs, t)`
      evaluates the laws once per stage, the nodal solver stays time-free
      and `apply_pressure_bcs` throws `std::logic_error` on an unevaluated
      law. `scheme_step` and `predictor_corrector_step` take t^n (before
      dt); the driver passes `r.t`. Stage times from thesis Eq. 2.42
      (checked in Sec. 2.6.1): order 1 at t^n, order 2's predictor at t^n
      and corrector stage at t^n + dt (`decisions.md`). Sod, Noh,
      Saltzman, Taylor-Green and LeBlanc layer 225 dumps byte-identical to
      the previous build's
- [x] Tests: P* equal to the gas pressure (a constant and a law) keeps a
      state at rest on the distorted mesh at both orders; P* = P + 0.1
      pushes the x_max nodes in at the two-shock speed solving
      rho (a + Gamma |V|) |V| = dP (the acoustic rate dP / (rho a) for small
      dP), with the last cell's dV and dE by hand (first step);
      a recording law is called at {t^n} at order 1 and {t^n, t^n + dt} at
      order 2, and the step equals the hand-built one with each stage's
      constant P* (red when the corrector uses t^n: checked by mutation);
      `apply_pressure_bcs` with a law, `at_time`, `kidder_pressure` values
      (h = 1/2 at tau_1: x16 at gamma = 2, x32 at 5/3); deck parsing and
      rejections; through the driver, a Kidder law with t_focus inside the
      run fails one step earlier at order 2 (its corrector reaches t_focus
      first)

## Task 22 — Sedov (cylindrical) — ✅ DONE (order 2 in Task 22b)
Files: decks, `src/io/deck.{hpp,cpp}` and `src/app/driver.{hpp,cpp}` (the
energy-spike initialization), `scripts/{gen_oracle_data,convergence}.py`,
oracle data, tests, `docs/vv_catalog.md`. Also changed:
`scripts/plot_comparison.py` (`--radial`), `docs/{deck_format,decisions}.md`,
`README.md`, the figure.
- [x] Initialization: `initial.energy_spike: {"at": [x, y, z],
      "energy_per_length": E}`; E L_z (slab thickness) goes into the cells
      with a node at `at`, split by mass, replacing their background eps.
      Decks `decks/convergence/sedov_{30,60,120}.json`, E = 0.246019.
      Tests: parsing and rejections; the corner cell holds E L_z, an
      interior node's four cells share it, a point with no node throws
- [x] Oracle: ExactPack `Sedov(geometry=2, eblast=4 x 0.246019)` at t = 1,
      every 0.001 on r in [0, 1.7] (the box corner is at 1.697), shock at
      1.0000005 as the jump (`tests/oracle_data/sedov.json`). Family
      `sedov` in `convergence.py`: radial L1 per unit length, shock = the
      densest cell's radius (gated within 0.05 of 1 at the finest), peak
      rho and the symmetry spread reported
- [x] Tests (order 1): `hydro_run: cylindrical Sedov at order 1, 30x30`
      (~7 s): energy and mass to 1e-12, v_z ~ 0, diagonal mirror symmetry,
      the gas ahead untouched, shock within 0.05 of 1 and at the measured
      0.9677, peak rho 5.007, radial L1 0.1664. Order 1 at 30/60/120: L1
      0.166, 0.114 (listed as 0.116 at first: a slip, Task 22b), 0.052; shock 0.968, 0.981, 0.992 (`vv_catalog.md`,
      "Sedov")
- [x] **Order 2 with SP-V fails** at every resolution (fixed in Task 22b) (negative eps in a
      cold cell just ahead of the shock, step 85 at n = 30). Cause: SP-V
      limits V only along u_c = V_c/|V_c|, and a ~1e-7 tangential
      precursor velocity passes the 1e-8 "negligible speed" threshold
      (Task 13), so the radial gradient is left unlimited. With no limiter
      order 2 runs; with the threshold at 1e-2 (throwaway build) it runs
      and beats order 1 (L1 0.110 and 0.048 at 30 and 60, shock 0.981 and
      0.991). **Decision** (Luca, 2026-11-26): **(a)**, built in Task
      22b. The options were:
  - (a) Fix the SP-V direction rule (e.g. a relative threshold like 1e-2,
        or u_c from the pressure gradient when |V_c| is small against its
        neighbours), re-checking the v0.2 dumps and gate. Smallest change;
        the rule for V_c ~ 0 is already our choice, not the paper's
  - (b) The MM limiter (thesis Sec. 2.4), as Task 16 planned for an SP-V
        failure on Sedov
- [x] Cost (taken up in Task 22b): order 1 at 120 took 5185 steps, 32 min with the machine
      shared (steps x3.2 per doubling: dt is set by the hot core). Order 2
      at 120 would be ~1 h, above the ~15 min budget; the 120 size (or the
      budget) needs revisiting with the decision above
- [x] Risk (thesis Sec. 3.5): at order 1 no node crossing and no
      tangling up to 120 (it runs; mirror symmetric to 7e-14)
- [x] Profile overlay, order 1 at 120: `docs/figures/profiles_sedov_120.png`
      (density, radial u, P, eps against r). Order 2 waits for the fix. The
      thesis's Figs. 3.13-3.15 are the spherical problem, so not overlaid

## Task 22b — SP-V velocity direction for near-rest cells; Sedov at order 2 — ✅ DONE
Decided in Task 22, option (a): the SP-V rule for the direction u_c is
fixed rather than replaced by the MM limiter. Files:
`src/hydro/limiter.{hpp,cpp}`, `tests/unit/test_limiter.cpp`,
`tests/unit/test_driver.cpp`, `scripts/convergence.py` (if needed),
`docs/{decisions,vv_catalog,roadmap}.md`, `README.md`, the Sedov figure.
- [x] The rule: u_c = V_c / |V_c| only when |V_c| > 1e-2 of the largest
      |V_c'| over C(P(c)); otherwise the pressure-gradient direction, else
      e_x (`kNegligibleSpeed` in `limiter.cpp`, was 1e-8). Justified by a
      sweep with the threshold read at run time (throwaway build): Sedov
      30 at order 2 fails at 1e-8 and 1e-6, and every value from 1e-5 to
      3e-1 runs with the same L1 (1.0429e-1, 1.0432e-1 at 3e-1), so 1e-2
      is inside a flat band, not tuned to the gate. Recorded in
      `decisions.md`, "Limiter: SP-V", with the rejected alternative
      (|V_c| against |grad V| h)
- [x] Unit test first: `velocity_limiters: projection direction and the
      V_c = 0 fallback`, section "V_c near rest, tangential to the
      gradient": V_c = 2e-8 e_x next to neighbours at 0.1 with dV_y/dy,
      chi_V = 2/3 (red at 1.0 before). The "V_c != 0" section's V_c =
      1e-3 e_y sat at the new threshold: now 2e-3 (limited along V_c) and
      5e-4 (counts as at rest)
- [x] Regressions, order 2 against the previous build: Noh and
      Taylor-Green (unlimited and SP-V) byte-identical; Sod 1.6e-15 and
      LeBlanc layer 225 3e-13 in density (round-off); Saltzman changed in
      its shock cells only (x in [0.60, 0.83], up to 1e-2 mid-jump, 1122
      steps instead of 1121; the shock enters P = 0 gas on the skewed
      mesh). v0.2 gate passes; Saltzman's order-2 L1 7.041e-2, 3.104e-2,
      1.557e-2 (was 7.030e-2, 3.102e-2, 1.559e-2), Sod, Noh, LeBlanc layer
      unchanged to 4 digits. Sod's mirror columns 1.2e-14 apart. Full
      ctest green (111)
- [x] Sedov at order 2 on 30/60/120: L1 1.043e-1, 4.842e-2, 1.896e-02
      (order 1: 1.664e-1, 1.139e-1, 5.227e-2); shock 0.981, 0.991,
      0.999. The ctest is now `hydro_run: cylindrical Sedov at both
      orders, 30x30` (order 2: shock 0.9807, peak 5.650, L1 0.1043,
      energy to 2e-14, mirror 8e-14). Overlay with both orders:
      `docs/figures/profiles_sedov_120.png`
- [x] Cost: order 2 at 120 took 90.6 min of CPU time (5233 steps; 9.0 h
      wall clock on the shared desktop, so the CPU time is the measure).
      Order 1 at 120 took 32 min in Task 22. Both above the ~15 min
      budget. **Decided** (Luca, 2026-11-30): 120 stays the finest Sedov
      mesh; the physics goes first (Tasks 23-25), and the cost is v0.3.5's
      target (Sedov 120 at order 2 inside the budget, `roadmap.md`)

## Task 23 — Kidder isentropic compression (cylindrical shell) — ✅ DONE (the gate fails; Tasks 23b, 23c)
Files: decks, deck/driver support for the initial profile (as
`initial.taylor_green` was done), the Task 21 pressure law,
`scripts/convergence.py`, tests, `docs/vv_catalog.md`. Also changed:
`scripts/plot_kidder.py` (new: the radii against time need the node
probes, which `plot_comparison.py` does not read), `docs/{deck_format,
decisions,roadmap}.md`, `README.md`, the figure. `bc` needed nothing.
- [x] Initial profile (thesis Eq. 3.10, gamma = 2 in 2D) and boundary
      pressures (Eqs. 3.13-3.14, h^-4), on the polar mesh (Task 20), to
      tau_1 = 0.188746. `initial.kidder: {"rho_inner", "rho_outer"}`
      (defaults 1, 2), the radii from the polar mesh's r range (needs
      `mapping: "polar"` and r_min > 0), P = rho^gamma at rest, sampled at
      each centroid's radius. Decks `decks/convergence/kidder_{10,20,40}.json`
      (n x 4n x 1, slab 0.1/n, p0 = 1 and 4, t_foc = 0.21794494717703364)
- [x] Exact solution in closed form: `app::kidder_density`,
      `kidder_focus_time`, `kidder_h`, `kidder_exact_density` (h^-2
      rho0(r / h)) in `driver.{hpp,cpp}`, and `kidder_exact` in
      `convergence.py`. Family `kidder` (sizes 10/20/40): radial L1, the
      inner/outer radii (mean node radius per surface), the entropy max_c
      |P / rho^2 - 1|, gated as `roadmap.md` words it
- [x] Tests: `parse_deck: the Kidder shell profile` (defaults, radii from
      the mesh, rejections), `kidder: the initial profile and the exact
      solution` (Eq. 3.10's end values, Eq. 3.12 at gamma = 5/3 gives the
      thesis's 0.254345, h = 1/2 at tau_1, the surface pressure equals
      `kidder_pressure`, mass conserved by the exact motion),
      `initial_state: the Kidder profile at the cell centroids`, and
      `hydro_run: Kidder's shell to tau_1, 10x40` (~10 s: order 1, SP-V,
      unlimited; measured L1, radii, entropy, symmetry, mass; order 1
      makes entropy only). Full ctest green
- [x] **The v0.3 gate fails on Kidder** (`vv_catalog.md`, "Kidder"). At
      40 x 160, radii 0.44741/0.49919 (order 1), 0.44977/0.49988 (order
      2), within 1%; rates 0.88 and 1.81, order 2 above order 1. But the
      entropy is 0.090 (order 1) and 0.108 (order 2, SP-V) against
      1e-2, and SP-V's L1 is above order 1's at 10 x 40 (1.08e-2 vs
      6.78e-3). Order 1: entropy made in every cell at rate 1, the
      scheme's dissipation (1e-2 needs n ~ 360). SP-V: the interior is
      isentropic, but the cells on the curved pressure boundaries are
      extrema of their ghost-free neighbourhoods, so Barth-Jespersen gives
      chi = 0 there (first order, entropy 0.108 inner / 0.051 outer at
      40), and the inner ring loses its mirror symmetry (spread 0.18 at
      40). Unlimited order 2 meets every bound (entropy 4.2e-3, L1
      2.18e-4, rate 1.89, symmetric to 1e-11). **Decided** (Luca,
      2026-11-30): **(a)**, built in Task 23b, before Guderley (which runs
      SP-V with an outflow boundary, so its numbers are measured once, on
      the final limiter); (b) only if (a) does not meet the gate; and the
      entropy bound reworded to order 2 only (`roadmap.md`). The options
      were:
  - (a) Boundary values in the limiter's controls: at a pressure
        boundary, P* as a control for P; for V, the boundary nodes'
        first-order V_p (the nodal solve the gradients already use). A
        boundary cell is then no longer an extremum by construction.
        Small, local to `limiter.cpp`; its own task, with a regression
        pass over the v0.2 and v0.3 dumps (outflow boundaries too)
  - (b) The MM limiter (thesis Sec. 2.4), the gate's stated fallback for
        an SP-V failure on Kidder; the thesis shows it clean on Kidder
        (Fig. 3.19). Larger: a new limiter and its own task
  - Separately, the order-1 entropy bound: 1e-2 is out of reach for a
        first-order scheme at 40 (0.09, rate 1). Either it applies to
        order 2 only, or order 1's entropy is reported with its rate.
        The gate's wording is Luca's (still "proposed" in `roadmap.md`)
- [x] Risk (thesis Sec. 3.6): exponential growth of mesh defects near the
      outer surface. A quarter shell on a polar mesh has no triple point,
      unlike the thesis's 3D mesh, so tau_1 should hold. It holds: no jet
      or tangling at tau_1, and every run at 10 and 20 also reaches tau_2
      = 0.99 t_foc (h = 0.141). Order 1 and unlimited stay symmetric to
      1e-11; SP-V's round-off asymmetry grows at the inner face (above)
- [x] Profile overlay: density scatter against r at tau_1 over the exact
      profile, and the inner/outer radii against t over h(t) r (the
      thesis's Figs. 3.17c-d and 3.19c-d), both orders, plus unlimited,
      at 10 x 40, the thesis's mesh: `docs/figures/profiles_kidder_10.png`

## Task 23b — SP-V with boundary values; Kidder's gate — ✅ DONE (the gate still fails; MM limiter next, Task 23c)
Decided in Task 23, option (a). Files: `src/hydro/limiter.{hpp,cpp}` (and
the caller in `src/hydro/gradients.cpp` or `scheme.cpp`, if the nodal
values must be passed in), `tests/unit/test_limiter.cpp`,
`tests/unit/test_driver.cpp`, `docs/{decisions,vv_catalog,roadmap}.md`,
`README.md`, the Kidder (and any changed) figures. Also changed:
`tests/unit/test_hydro.cpp` (its `limited_corners` helper is "one
second-order stage", so it now passes the nodal values like
`scheme.cpp`).
- [x] The rule: the SP-V controls of a boundary cell also include the
      first-order nodal values at its own boundary nodes (the nodal P
      and V_p that `cell_gradients` already sums over the boundary faces),
      so the limiter sees the stencil the gradient used. Try it for every
      boundary type first; narrow it to pressure boundaries only if a
      v0.2/v0.3 result gets worse. Record the rule and the choice in
      `decisions.md`, "Limiter: SP-V". New overloads of
      `pressure_limiters`/`velocity_limiters` take the nodal values and the
      `BoundarySet`; `second_order_fluxes` passes its first-order `P1`, `V1`.
      **Narrowed to Pressure boundaries**: on every type, the slab's z walls
      made every cell of a 2D run a boundary cell, and Sedov 60 at order 2
      got worse (L1 5.62e-2 from 4.842e-2; Noh 200 and Sedov 30 better, Sod
      level, Kidder the same as with Pressure only)
- [x] Unit test first, red before: `limiters: pressure-boundary nodal
      values bound a boundary cell's extrapolation`. P and V linear in x
      on a 4x4 slab, pressure boundaries at x = 0, 1: chi = 1 in every
      cell with the nodal values (0 without them, and with walls only);
      interior faces' values are ignored, an extremum stays at 0. Red
      before (the overloads did not exist)
- [x] Regressions against the Task 23 build: only Kidder has a Pressure
      boundary, so every other order-2 dump is unchanged by construction;
      checked byte-identical on Sod 200, Noh 200, LeBlanc layer 225 and
      Sedov 30 (order 1 never calls the limiter). The v0.2 gate and the
      Sedov/LeBlanc v0.3 bounds therefore stand as recorded. Full ctest
      green
- [x] Kidder 10/20/40 at order 2: L1 3.407e-3, 1.056e-3, 2.934e-4 (was
      1.082e-2, 3.345e-3, 9.561e-4), now below order 1 at every n (2.0x,
      3.6x, 7.1x), rate 1.85; radii 0.44992/0.49994 at 40; ring spread
      1e-12 to 2e-11 (was 0.24 at 20). Entropy 0.112, 0.061, **0.032**
      (was 0.434, 0.217, 0.108): still above 1e-2. The ctest's values and
      the `vv_catalog.md` table are updated, and the figure regenerated
- [x] **The gate still fails**, so stopped as planned. The entropy is all in
      the inner ring (next ring 1.8e-4 at 40): chi_V ~ 0.12 there from start
      to tau_1. The first-order V_p at the inner pressure boundary moves
      inward faster than V_c (V_p . n = V_c . n + (P_c - P*) / Z), while
      the exact |V| is smallest there, so the boundary control lies on the
      wrong side of V_c and gives no room. **Decided** (Luca, 2026-11-30):
      keep the boundary values, the MM limiter is its own task (23c)

## Task 23c — MM limiter (thesis Sec. 2.4) for Kidder's inner face — ✅ DONE (the gate still fails; Task 23d next)
Decided after Task 23b (Luca, 2026-11-30). Target: Kidder's order-2
entropy <= 1e-2 at 40 (0.032 with SP-V, all in the inner ring), with the
v0.2 and v0.3 results re-measured on it. Before Guderley, which then runs
on the final limiter. Files: `src/hydro/{limiter,scheme}.{hpp,cpp}`,
`src/io/deck.cpp`, `scripts/convergence.py` (`--limiter`),
`tests/unit/{test_limiter,test_driver}.cpp`, `docs/{decisions,vv_catalog,
roadmap,deck_format,backlog}.md`, `README.md`.
- [x] Scoped from the thesis: a third `Limiter` value, `"mm"`, next to
      SP-V, not replacing it (the thesis builds MM for 1D and radial flows
      and does not run it on Taylor-Green). `minmod`, `node_gradients`
      (Eqs. 2.32-2.33, dual volume = corner volumes, the boundary part with
      the first-order P_cfp and V_p on every boundary face) and
      `mm_gradients` (Eqs. 2.36-2.38, xi from the cell's Green pressure
      gradient, e_r where zero) in `limiter.{hpp,cpp}`; `second_order_fluxes`
      swaps the gradients for MM's with chi = 1. `decisions.md`, "Limiter:
      MM"
- [x] Unit tests first, red before (the functions did not exist):
      `minmod: thesis Eq. 2.39 by hand`, `node_gradients: exact for linear
      fields, boundary nodes included` (where that holds: interior nodes,
      and in-plane on a slab except at the rectangle's corners; the test's
      first version claimed every boundary node, which the thesis's scalar
      v_p does not give: the test's claim was wrong, not the code), `mm_gradients: projections
      on the pressure-gradient direction` (linear fields, the 1D limit,
      the e_r fallback, an extremum), and `"mm"` in `parse_deck: the scheme
      block`
- [x] Kidder 10/20/40 with MM: L1 6.284e-3, 3.708e-3, 1.997e-3 (rate
      0.89; SP-V 2.934e-4 at 40, rate 1.85), radii 0.45006/0.50035 at 40,
      entropy 0.132, 0.066, **0.033**. **The gate still fails**, and MM is
      worse than SP-V on every metric. The ctest `hydro_run: Kidder's shell
      to tau_1, 10x40` has an MM case with these numbers. SP-V dumps are
      byte-identical to Task 23b's (Kidder 10, Sod 200, Noh 100 at order
      2); full ctest green (119)
- [x] Why (throwaway builds at 10 x 40, `vv_catalog.md`, "Kidder"): (i) Eq.
      2.38 keeps only the xi xi part of grad V, so the hoop strain (h'/h)
      e_theta e_theta is dropped in every cell: entropy in every ring at
      rate ~1 (0.012 mid-shell at 40, above 1e-2 on its own); (ii) the
      inner-face nodes' dual cells take the first-order V_p, the same value
      that defeated SP-V: their projected gradient is +12 against the
      interior's -0.2, so minmod is 0 there at every step
- [ ] Not done: the v0.2/v0.3 re-measurement on MM. It was for the case
      where MM became the final limiter; it did not, so the hours of runs
      (Sedov 120 alone ~1.5 h CPU) were not spent
- [x] **Decided** (Luca, 2026-12-02), after the options below: (1) check
      with the exact velocity whether the boundary data is the whole
      story; (2) if so, fix SP-V's pressure-boundary controls (Task 23d),
      else revisit the bound on its merits; Guderley (Task 24) may start
      in parallel, since its outflow boundary is untouched by either; MM
      stays opt-in until Guderley reports it next to SP-V, removed if it
      is not better there. Before that decision it was open; stopped per
      the task workflow, nothing tuned. What the runs show: the inner ring fails both limiters for
      the same reason, the gradients' boundary data (the first-order V_p
      at a pressure boundary moves with the half-cell jump P_c - P*, not
      the flow), so a third limiter will not fix it. Options:
  - (a) Keep SP-V for the gate; a new task on the gradients' boundary
        values at pressure boundaries (e.g. the boundary nodes' V_p from a
        solve that sees the reconstructed P~_c(x_p) rather than P_c, so
        the half-cell jump is not taken for a wave). Touches the
        gradients, so every limiter and the unlimited runs; to be scoped
  - (b) Keep or remove MM. Kept as `"mm"` here (tested, opt-in, changes
        no other run); Guderley is radial with a shock, the case the
        thesis built MM for, so it could be reported there next to SP-V.
        Removing it is one revert of this task's code
  - The gate's wording stays as it is: nothing here argues for a looser
        bound, since unlimited order 2 meets it (0.0042 at 40)
- [x] The check (throwaway builds, order 2, SP-V with the boundary values,
      only the inner face's V_p controls replaced): with the exact
      velocity (h'/h) x at the stage's time, entropy 0.021, 0.011,
      **0.0058** at 10/20/40, L1 2.30e-4 at 40 (unlimited 2.18e-4): the
      boundary data is the whole story. With the previous step's mean
      second-order V_p instead (the step's returned velocity; the first
      step falls back to the first-order V_p): entropy 0.0195, 0.0100,
      **0.0050**, L1 2.836e-3, 8.276e-4, 2.315e-4, radii 0.44994/0.49995
      at 40, rings symmetric to 2e-11. The outer face was left as it is
      (its ring is 3.9e-3 at 40 either way)

## Task 23d — SP-V: lagged second-order V_p as pressure-boundary controls — ✅ DONE (Kidder's gate met)
Decided 2026-12-02 (Luca), from Task 23c's check. Files:
`src/hydro/{limiter,scheme}.{hpp,cpp}`, where the lagged velocity is kept
(scheme/driver state, `src/app/driver.cpp` if it must carry it),
`tests/unit/{test_limiter,test_hydro,test_driver}.cpp`,
`docs/{decisions,vv_catalog,roadmap,backlog}.md`, `README.md`, the Kidder
figure. Also changed: `src/app/driver.hpp` (its comment on `run`).
- [x] The rule, **changed from "instead of" to "next to"** after the
      measurements: SP-V's velocity controls at the nodes of a Pressure
      boundary face are this stage's first-order V_p **and** the previous
      step's mean second-order V_p (what `predictor_corrector_step`
      returns; both stages take the same one); the first step, with none,
      keeps the first-order one alone. Measured at 10/20/40, order 2:
      instead of it on the inner face only, entropy 0.0195, 0.0100,
      0.0050 (Task 23c's probe, reproduced); instead of it on every
      Pressure face, 0.052, 0.025, **0.0124**, fails (at the outer face
      the previous V_p is the tighter control); both on every Pressure
      face, the inner-face numbers to every printed digit. Chosen: both,
      every Pressure face (no face singled out by side; a control is only
      added). Pressure controls unchanged. The lagged velocity is the
      driver's `node_velocity` (already kept for the timestep), passed as
      `previous_velocity` through `scheme_step`, `predictor_corrector_step`,
      `second_order_fluxes` to the `velocity_limiters` overload with
      boundary values (empty by default). Not in the dump: there is no
      restart yet, and v1.0's restart schema must carry it (`roadmap.md`,
      "Checkpoint/restart schema"). `decisions.md`, "Limiter: SP-V"
- [x] Unit tests first, red before (the overload and the parameter did not
      exist; the build failed): `velocity_limiters: the previous step's V_p
      bounds a pressure-boundary cell` (4x4 slab, V linear in x; the
      first-order V_p at x = 0 on the wrong side of V_c gives chi_V < 0.5
      alone, chi = 1 everywhere with the previous V_p added; empty = the
      first-order values alone; walls only: no effect), and `scheme_step:
      the previous step's V_p reaches both stages' limiters` (the step by
      hand with it in both stages, bit for bit; it changes both stages'
      V_p; order 1 and a closed box ignore it)
- [x] Kidder 10/20/40 at order 2: L1 2.836e-3, 8.276e-4, 2.315e-4 (rate
      1.84), entropy 0.0195, 0.0100, **0.0050**, radii 0.44994/0.49995 at
      40, rings uniform to 2e-11, as Task 23c's probe. `convergence.py
      --problems kidder`: **PASS**. The ctest's SP-V case updated (10 x
      40: 2.836e-3, entropy 0.0195; SP-V is now 6e-4 above unlimited, so
      its check is `<=` plus within 2e-3, not a strict ordering). Sod 200,
      Noh 200, Sedov 30 at order 2 byte-identical to the Task 23c build;
      full ctest green (121). tau_2 at 10/20 re-measured (`vv_catalog.md`)
      and the figure regenerated
- [x] The v0.3 gate's Kidder line marked met in `roadmap.md`

## Task 24 — Guderley converging shock (cylindrical) — ✅ DONE (finest mesh 100)
Files: decks, deck/driver support for an initial radial profile from a
table (e.g. `initial.radial_profile: "<oracle file>"`), oracle data,
`scripts/convergence.py`, tests, `docs/vv_catalog.md`. Also changed:
`src/io/deck.{hpp,cpp}` (`initial.radial_profile`, `output.dumps`; files
relative to the deck's directory), `src/app/{driver.hpp,driver.cpp,main.cpp}`,
`scripts/gen_oracle_data.py`, the new `scripts/plot_guderley.py`,
`docs/{decisions,deck_format,roadmap,backlog}.md`, `README.md`.
- [x] Setup per Task 16, **with two corrections** (`decisions.md`, "v0.3
      test problems", "Done in Task 24"): (1) ExactPack's Guderley takes t
      in Caramana-Whalen time but returns u and P in Lazarus time (u =
      -0.696 behind the shock is 5/6 of dr/dt_L, not of dr/dt), so a run
      from its t = 0 profile reaches its t = 0.6 state at t = 0.79997; the
      oracle is rescaled to Caramana-Whalen time (u / 0.750024322, P and
      eps / its square), so the times as decided hold (collapse 0.750024,
      shock 0.2607 at 0.6). (2) The outer boundary at **r = 3**, not 2: the
      Task 16 estimate used the Lazarus velocities; in the run's time a
      disturbance from r = 2 reaches r ~ 0.95 by t = 0.9, and changed the
      L1 on r <= 1 at 0.9 by 10% at 50 (r = 3 against 4: 5e-11). Same cell
      size, dr = 2/n: 75/150/300 x 20/40/80, still named 50/100/200. Start
      at t = 0 from the oracle's t = 0 profile at the centroid radii
      (`initial.radial_profile`), outflow at r = 3, one run to t = 0.9
      dumping every 0.1 up to 0.7 (`output.dumps`, new: a step cut to land
      on each, the dump bit for bit a run to its time), compared on r <= 1
      at 0.6 and 0.9. Oracle `tests/oracle_data/guderley.json`: t = 0, 0.6,
      0.9 every 0.001 on [0, 3] (from 0.001 at 0.9: r = 0 does not converge
      in ExactPack after the reflection), the shocks as jumps
- [x] Tests, written after the code (red before only in that the
      functions did not exist, so the build failed; an expectation of the
      profile test was wrong and fixed, not the code): `parse_deck: the
      radial profile from a table` (relative paths, the t = 0 profile,
      rejections), `radial_profile_at: linear between samples, one-sided at
      jumps`, `initial_state: the radial profile at the cell centroids`,
      `parse_deck: intermediate dumps`, `run: an intermediate dump is the
      state of a run to its time` (bit for bit, both orders), and
      `hydro_run: Guderley's converging shock to t = 0.6, 75x20` (~40 s,
      both orders: the shock within 0.0065/0.0075 of r_s(t) at t = 0.1 to
      0.6 and within 0.02 of 0.2607 at 0.6, L1, rings uniform, the density
      behind the shock within 2% past the start-up rings). To 0.6 only: the
      run to 0.9 takes minutes even at 50. Full ctest green (127). Existing
      decks byte-identical to the previous build (Sod 200, Kidder 10,
      Saltzman 50 at order 2, LeBlanc layer 225 at order 1)
- [x] Results (`vv_catalog.md`, "Guderley"): L1 at 0.6, order 1 9.633e-2,
      5.208e-2, 2.792e-2 (rate 0.90), order 2 8.511e-2, 4.968e-2, 2.573e-2
      (0.95); at 0.9 (50, 100) order 1 0.1828, 0.1041, order 2 0.1209,
      0.0615. Shock at 0.6, finest: 0.2617 (order 1), 0.2600 (order 2):
      **the gate's shock bound is met**; order 2 below order 1 everywhere
      measured. Finest mesh 100 (below): shock 0.2623 and 0.2584
- [x] Risk: the axis cells work (no NaN, no tangling, the axis node
      pinned); after the reflection, at order 2 only, the axis prisms vary
      from the walls to the diagonal (8% in ring 0 at 50, mirror symmetric,
      4e-5 of the compared volume: reported, not gated). The cold gas
      needs no `dt_initial` (the shocked gas bounds dt). Found: the start-up
      error of the sharp initial shock (two rings with a density deficit
      for the whole run). Symmetry is measured per ring, not per radial
      bin (bins mix the compressed rings)
- [x] Profile overlay: density, u, P scatter on r <= 1 at t = 0.6 and 0.9
      over the exact profiles, and the shock radius against t over r_s(t),
      both orders, at **100** (`docs/figures/profiles_guderley_100.png`,
      `scripts/plot_guderley.py`): the finest mesh with both orders at 0.9
- [x] MM next to SP-V (the Task 23c decision): order 2 with MM, L1 at 0.6
      1.285e-1 (50) and 7.875e-2 (100), above SP-V (8.511e-2, 4.968e-2)
      and above order 1 (9.633e-2, 5.208e-2); at 0.9 at 50 0.1805 (SP-V
      0.1209); rings not uniform (0.79 at 0.6 at 50, SP-V 1e-12). Not
      better than SP-V, so by that decision MM is to be removed (one
      revert of Task 23c's limiter code, its tests, the deck option and
      `convergence.py --limiter mm`); **not done here**, a task of its own
      (Task 24b, done)
- [x] **Decided (Luca, 2026-12-12): the finest Guderley mesh is 100**,
      option (b) below; the 200 runs were stopped after ~2 h each, their
      t = 0.6 results kept in `vv_catalog.md`; `convergence.py`'s family
      is 50 and 100, so two resolutions at t = 0.9 (the gate's "3
      resolutions" to word in Task 25). Why: after the collapse dt is set
      by the hot, compressed axis prisms, so the steps grow ~4x and the
      cost ~16x per doubling: 100 took 22 min (order 1) and 118 min (order
      2) of CPU, so 200 needs ~6 h and ~31 h. Both were started at the end
      of Task 24 and stopped. Options were: (a) let them
      finish and record the 0.9 row and the 200 figure (the gate's item 1,
      every run reaches its final time, needs it); (b) the finest Guderley
      mesh at 100 (the gate's shock bound is met at 200 already, from the
      0.6 dumps); (c) wait for v0.3.5's speed-up (the axis prisms' dt is the
      target, `roadmap.md`)

## Task 24b — Remove the MM limiter — ✅ DONE
By the Task 23c decision (Luca, 2026-12-02): MM stayed opt-in until
Guderley reported it next to SP-V, to be removed if it is not better
there. Task 24: worse than SP-V and than order 1 at t = 0.6 (50, 100), and
not symmetric. Files: `src/hydro/{limiter.hpp,limiter.cpp,scheme.hpp,
scheme.cpp}`, `src/io/deck.cpp`, `scripts/convergence.py`,
`tests/unit/{test_limiter,test_driver}.cpp`, `docs/{deck_format,decisions,
vv_catalog,roadmap,backlog}.md`, `README.md`.
- [x] Reverted Task 23c's MM code: `minmod`, `NodeGradients`,
      `node_gradients`, `mm_gradients` (`limiter.{hpp,cpp}`, and the
      includes they needed), `Limiter::MM` and `scheme.cpp`'s branch,
      `"mm"` in `deck.cpp` (the message back to `expected "sp-v" or
      "none"`), `"mm"` in `convergence.py --limiter` (the option stays,
      `sp-v` or `none`). `test_limiter.cpp` back to its pre-23c form
      (the three MM tests and their helpers); the Kidder ctest's MM case
      and its `MM above SP-V` check removed, its numbers kept in the
      comment
- [x] Test: `parse_deck: the scheme block` now rejects `"mm"` (it
      parsed before; the check was written after the code, not run red).
      Full ctest green (124: 127 less the three MM unit tests)
- [x] Dumps byte-identical to the Task 24 build (`cmp`, 14 runs): Sod
      (default deck) at orders 1 and 2, Sod 200 and Noh 200 at order 2,
      Noh 200 order 1, Kidder 10 at order 1, SP-V and unlimited, Sedov 30
      and Saltzman 50 at order 2, LeBlanc layer 225 order 1, Guderley 50
      to t = 0.3 at both orders, Taylor-Green unlimited at order 2
- [x] Records kept: `vv_catalog.md` (Kidder's MM rows, Guderley's "MM
      next to SP-V") and `decisions.md` ("Limiter: MM") say it was
      removed and keep what it measured; the code is at commit d02a4ab

## Task 25 — v0.3 acceptance — ✅ DONE (gate met; its wording awaits Luca)
Files: `scripts/convergence.py` and its successor `make_report.py`,
`docs/{vv_catalog,roadmap}.md`, `README.md`, figures. Also changed:
`scripts/taylor_green_convergence.py` (`run_one`, `rows`, `--reuse`), the
new `scripts/plot_taylor_green.py`, this backlog. No C++ change.
- [x] All four families in one convergence table and figure
      (`vv_catalog.md`, "v0.3 convergence", `docs/figures/convergence_v0.3.png`),
      every number equal to its task's. The gate as worded in Task 16
      **passes**; `convergence.py` now also checks item 2 (the error falls
      with resolution, at both orders) and item 1 (a run that fails
      fails the gate). Guderley's "3 resolutions" worded in `roadmap.md`:
      50, 100, 200 at t = 0.6 (200 run to 0.6 only, ~8 and ~46 min of
      CPU), 50 and 100 at t = 0.9; the shock bound at 100, as decided.
      **The gate as a whole is still marked proposed** (Task 16's open
      item): v0.3 is accepted when Luca agrees its wording
- [x] `make_report.py` (DoD item 6): one command for every V&V table
      (v0.2, Taylor-Green, v0.3; `build/report/report.md`) and figure
      (`docs/figures/`), the expensive families behind `--expensive`. It
      keeps the decks and dumps in `build/report/dumps` and reuses a run
      whose deck is unchanged (`convergence.py --reuse`, and
      `taylor_green_convergence.py --reuse`), so the expensive runs are
      paid once per build; `--fresh` after a code change. Costs on this
      2-core machine: ~2.5 h with `--expensive`, ~20 min without.
      Found on the way: a reused deck must hold absolute dump paths
      (`run_one` resolves its work directory), else a cache written from
      another directory reruns
- [x] Profile overlays: v0.2's (Sod, Noh, Saltzman at 200) and v0.3's
      regenerated by `make_report.py` (identical to the hand-made ones but
      for the legend's "SP-V"); Taylor-Green new,
      `docs/figures/profiles_taylor_green_160.png`
      (`scripts/plot_taylor_green.py`): the order-2 mesh at t = 0.5
      coloured by pressure error, and pressure and y-velocity of the cells
      within half a cell of y = 1/2 against x, both orders, over the exact
      profiles
- [x] v0.3.5 broken down (Tasks 26-30, below) and v0.4's backlog written
      (Tasks 31-39, below, with two open questions for Luca from the
      paper: remap is part of the paper's AMR, and the triple point in
      v0.4's gate is multi-material)

## After Task 25
v0.3 is done when the gate agreed in Task 16 is met.

## v0.3.5 — performance on one machine (scheduled 2026-11-30, after Task 25)
Luca, 2026-11-24: correctness first; speed waits until the physics is
established. Scheduled 2026-11-30 as milestone v0.3.5 (gate in
`roadmap.md`, "v0.3.5 and parallelism"): serial and OpenMP only; MPI
comes with p4est in v0.4. Broken down in Task 25 from the candidates
recorded then. From Task 18 (`NOTES.md`): ~40 us per cell-step at order
2, ~3.4 KB peak memory per cell (a 100^3 3D mesh would need ~3.4 GB), the
nodal solves ~85% of a step (4 Newton evaluations per solve, each four
passes over the corners). The machine is an i7-7500U, **2 cores** (4
hardware threads): threads give at most ~2x here, so the gate's target
(Sedov 120 at order 2 from 90.6 min of CPU to ~15 min, ~6x) needs ~3x
from serial work first. Every task: every reference dump bit-identical
(Task 26's check), the speedup measured with Task 26's benchmark, one
change per task.

## Task 26 — Benchmark and bit-identity baseline — ✅ DONE
Files: new `scripts/benchmark.py`, new `tests/reference_dumps/` (hashes
only), `docs/{NOTES,roadmap}.md`. Also changed: `README.md` (status),
this backlog.
- [x] Agree the v0.3.5 gate with Luca (`roadmap.md`, agreed 2026-12-14):
      dumps bit-identical to this task's reference (fixed, never
      rewritten); 1, 2 and 4 threads plus the build without OpenMP;
      Sedov 120 at order 2 in ~15 min of **wall** time at the best of
      those thread counts
- [x] `scripts/benchmark.py`: a fixed set of decks (Sod 200 and Noh 200
      at both orders, Sedov 60, Kidder 20, Guderley 50 to t = 0.6, Taylor-
      Green 80, all at order 2 unless stated), CPU time best of 3, peak
      RSS, and the SHA-256 of each dump against
      `tests/reference_dumps/hashes.json`, written from the build before
      any v0.3.5 change (`--write-reference`). One line per deck: time,
      speedup against the reference timings, identical or not.
      Done, plus wall time (the gate's clock; the speedup is in wall
      time) and a check that the repeats agree with each other. The
      reference is from 5f52304; every deck was deterministic over 3
      repeats; ~9.4 min per repeat (`NOTES.md`, "Task 26")
- [x] Profile the current step again (`perf`, or Task 18's scratchpad
      method): the parts' shares since Tasks 22b-23d (SP-V boundary
      controls) and the allocation count per step; record in `NOTES.md`.
      The order of Tasks 27-29 follows from this. gprof (`perf` is
      blocked on this machine) and a malloc counter: the nodal solves
      79-88%, the SP-V boundary controls <1%; Newton 6 evaluations per
      solve on Sedov against 4 elsewhere; 794k mallocs per step on Sedov
      60, mostly `solve_nodal_velocity`'s per-node tangent bases. Order
      unchanged (27, 28, 29); Task 27's items refined below

## Task 27 — The Newton loop — ✅ DONE
Files: `src/hydro/{hydro,scheme}.{hpp,cpp}`, `src/bc/bc.{hpp,cpp}`,
`docs/{decisions,NOTES,backlog}.md`, `README.md`.
- [x] Per-solve quantities once: |Sn|, the corner velocity's normal part
      and S |P| per corner face; each node's tangent basis
      (`bc::tangent_basis`, fixed arrays, no allocation) and the boundary
      pressure forces (`bc::pressure_bc_forces`) once per **stage**, shared
      by its two solves (`NodalBoundary`, `nodal_boundary`). Not done, by
      design: Sn x Sn / S per solve, since `Z * Sn[i] * Sn[j] / S` rounds
      differently from `Z * (Sn x Sn / S)` (`decisions.md`, "Speedups keep
      every floating-point operation"). The face-area vectors stay per
      stage: each face once instead of twice in `cell_face_vectors` was
      measured and gave nothing; `stable_dt` recomputes the next
      predictor's geometry (one `cell_face_vectors` per step, ~2%), but
      sharing it crosses into `timestep` and the driver: left for Task 28
- [x] One pass per Newton evaluation: Z, M, B, the flux scale and the
      Jacobian together, M and J accumulated as SSE2 pairs (one `divpd`
      for both divisions by S); `scaled_impedances` and `nodal_flux_scale`
      removed. No allocation per iteration (buffers kept across the
      iterations of a solve; per solve ~8 vectors, negligible)
- [x] Dumps bit-identical on the whole benchmark (3 repeats), ctest green
      (124). Speedup per change and overall in `NOTES.md`, "Task 27":
      1.34-1.72x in wall time, Sedov 60 1.72x (332 to 193 s)

## Task 28 — Memory per cell — ✅ DONE
Files: `src/hydro/{hydro,scheme,limiter}.{hpp,cpp}`, `src/bc/bc.{hpp,cpp}`,
`src/app/driver.cpp`, `tests/unit/{test_bc,test_limiter}.cpp`,
`docs/{decisions,NOTES,backlog}.md`, `README.md`. `gradients` unchanged.
- [x] Fewer temporaries per cell: the predictor updates the state in place
      and restores a copy of its moving fields (not a copy of the whole
      state with its mesh); the gradient stage's arrays freed before the
      second solve; no S|P| array in the solve; one `bc::WallBasis` per
      node for the walls and their tangent space. Live memory per cell
      3357 to 2605 B (-22%) on Sedov, 3381 to 2564 on Taylor-Green
      (160x160 to 320x320 difference, `NOTES.md`, "Task 28"). Found on the
      way: on large meshes **RSS grew with every step** (Sedov 320: 4.2 GB
      after 30 steps for 330 MB of data), glibc fragmentation from ~5
      million small allocations per step; fixed by allocating none per
      node or cell (`bc::WallNormals`, fixed arrays; `decisions.md`). RSS
      per cell is now the live heap, flat in time. A `mallopt` threshold
      was tried instead and rejected (0.84-0.91x where it bites). Time:
      1.04-1.19x against Task 27 on the benchmark, Sedov 60 1.12x
- [x] `node_neighborhoods` built once per run by the driver, flat
      (`NodeNeighborhoods`, offsets and cells), handed to the limiters
      through `scheme_step`; the functions without it build their own
- [x] Dumps bit-identical: the whole benchmark, 3 repeats, deterministic;
      ctest green (124). Not done: `stable_dt`'s face vectors shared with
      the next predictor (Task 27's leftover, ~2%, below the benchmark's
      resolution), and `StageFluxes::forces` as per-cell sums (tests read
      the corner forces)

## Task 29 — OpenMP threads — ✅ DONE
Gate: `roadmap.md`, "v0.3.5 and parallelism", item 1 (every benchmark dump
bit-identical to `tests/reference_dumps/hashes.json` at 1, 2 and 4 threads
and from the build without OpenMP). Rules: `decisions.md`, "Speedups keep
every floating-point operation" and "No heap allocation per node or per
cell in a step". Machine: i7-7500U, **2 cores, 4 hardware threads**, so
expect at most ~2x; 4 threads are hyperthreads.

Files: `CMakeLists.txt` and the `src/*/CMakeLists.txt` that need OpenMP,
`src/mesh/mesh.{hpp,cpp}` (the node-corner map), `src/hydro/*`,
`src/timestep/timestep.cpp`, `src/app/driver.cpp`, `scripts/benchmark.py`
(`--threads`), `tests/unit/{test_mesh,test_driver}.cpp` (and the test
files whose call sites change with the interface below),
`docs/{decisions,NOTES,backlog}.md`, `README.md`. `src/bc` only if a loop
there is made parallel (none needs to be: see below).
Done as specified, `src/bc` unchanged. Also changed: `src/hydro/scheme.hpp`
(`step_topology`, the `StepTopology*` parameters), `src/hydro/limiter.hpp`
(`NodeNeighborhoods` moved to `hydro.hpp`), `src/hydro/{gradients,
limiter}.cpp`, `tests/unit/CMakeLists.txt` (ctest at one thread, below),
`.gitignore` (`build-serial/`). No test call site changed: the new
parameters are trailing and optional.

Interface, fixed here so it is not invented mid-task:
- `CMakeLists.txt`: `option(HYDRO_OPENMP "Use OpenMP threads" ON)`;
  `find_package(OpenMP)`; when on and found, link `OpenMP::OpenMP_CXX` to
  the libraries with parallel loops. Off or not found: the same sources
  build serially (pragmas only, no `omp_*` calls outside `#ifdef _OPENMP`).
  Thread count from `OMP_NUM_THREADS`, no deck key.
- `mesh::NodeCorners node_corners(const Mesh& m)`, flat like
  `NodeNeighborhoods` (`offset` per node, then entries): for node p, every
  (cell c, local face l, face node n) with `cell_nodes[c][kHexFaceNodes[l][n]]
  == p`, **in the order the serial loop visits them: c ascending, then l,
  then n**. Not one entry per (c, corner): each corner is on three faces,
  and on a polar axis prism two corners of one cell are the same node, so
  per-corner order would change the sums. Plus, for the initial guess of
  `nodal_velocities`, the (c, k) corners of each node in (c, k) order.
- The topology built once per run: replace Task 28's
  `const NodeNeighborhoods* neighborhoods` parameter (on
  `second_order_fluxes`, `predictor_corrector_step`, `scheme_step`) with
  `const StepTopology* topology` (`hydro.hpp`: `NodeNeighborhoods` and
  `mesh::NodeCorners`), built by the driver; null: built where needed, as
  now. `lagrangian_step` (order 1) and `nodal_velocities` take it as a
  trailing optional argument too, so existing call sites (tests) compile
  unchanged.

What runs in parallel (`schedule(static)`; the results must not depend on
the schedule):
- **Cell loops** writing only cell c's entries: `cell_face_vectors`,
  `cell_thermo`, `corner_impedances`, `nodal_pressures`, `corner_forces`,
  `update_cells`, `cell_gradients`, `cell_centers`,
  `reconstructed_corners`, the two limiters, `source_power`, `stable_dt`'s
  loop, the per-corner-face setup in `nodal_velocities`.
- **Node loops**: `move_nodes`, the Newton residual and step loops,
  `nodal_boundary`'s `wall_basis` loop.
- **Scatters turned into gathers over `node_corners`** (each node summing
  its own entries in the serial order): the Newton assembly of M/J, B and
  the flux (all three are sums), and the initial guess's V and count.
  `assemble_nodal_system` (tests only) may stay serial.
- **Kept serial**, order-dependent and cheap: `bc::wall_constraints`
  (Gram-Schmidt in face order), `bc::pressure_bc_forces` and
  `apply_pressure_forces` (list order), `node_neighborhoods`/
  `node_corners` (once per run), dumps, probes.
- **Reductions**: only max/min (Newton residual and step, flux scale,
  speed, `cell_thermo`'s energy scale, `stable_dt`'s dt), exact in any
  order. No sum over cells may become a reduction.

Traps:
- **Exceptions must not leave a parallel region** (`std::terminate`).
  `cell_thermo` (non-positive volume, negative energy) and any other throw
  inside a loop: record the failure, and after the loop throw the one the
  serial loop would have thrown, the **lowest cell index**, with the same
  message (`test_driver.cpp` checks failing runs' messages).
- **No allocation inside parallel regions.** Worker threads that allocate
  get their own glibc arenas, the fragmentation Task 28 removed could come
  back. Arrays sized before the region; per-thread scratch in fixed
  arrays (the limiters' `controls`: at most 27 neighbours plus 48 boundary
  values in 3D, so a fixed capacity, checked). Check: Sedov 320, 30 and 72
  steps, at 2 and 4 threads, RSS flat (`NOTES.md`, "Task 28", how
  measured).
- One parallel region per loop is fine; no nested parallelism.

Steps, each measured (`benchmark.py`, hashes) before the next:
1. Build option, `--threads N` in `benchmark.py` (sets `OMP_NUM_THREADS`,
   printed in the header), `node_corners` with its unit test, the
   `StepTopology` plumbing, the gathers **run serially**: dumps identical
   and the serial time (the gather may cost; record it).
2. The parallel loops: dumps identical at 1, 2, 4 threads.
3. Wall time at 1, 2, 4 threads against the serial build, a second build
   directory that must not share `build/_deps` (it would overwrite the
   main build's dependency makefiles, Task 22):
   `cmake -S . -B build-serial -DCMAKE_BUILD_TYPE=RelWithDebInfo
   -DHYDRO_OPENMP=OFF -DFETCHCONTENT_SOURCE_DIR_CATCH2=$PWD/build/_deps/catch2-src
   -DFETCHCONTENT_SOURCE_DIR_JSON=$PWD/build/_deps/json-src`.

- [x] Cell and node loops in parallel as above; the node sums as gathers in
      the serial order; only min/max reductions. Also parallel, being
      per-cell or per-node too: `first_order_corners`, `apply_source`,
      the predictor-corrector's mean V_p. The gathers visit the nodes in
      `NodeCorners::order` (first reached by a loop over the cells, an
      addition to the interface above): it changes no sum, and in node-
      number order the gathers cost 18% serially on the thin Sod and Noh
      meshes (7-14% in this order, 2-3% on the 2D decks). The limiters keep
      the range of their controls as they go (first smallest, last largest,
      as `std::minmax_element`), so no scratch array per thread was needed.
      `step_topology(mesh, scheme)` (`scheme.hpp`) builds the
      `StepTopology` for the driver and for the null-topology paths
- [x] Test (ctest, in `test_driver.cpp` like the probe test): `hydro_run`
      with `OMP_NUM_THREADS` = 1, 2, 4 on small decks covering every path
      (Sod order 1; order 2 SP-V with a pressure boundary and walls, e.g.
      Kidder at a few cells; a polar axis, e.g. Guderley, a few steps),
      dumps byte-identical across thread counts. Plus, by hand: the whole
      benchmark at 1, 2, 4 threads and from the serial build, against the
      reference hashes. Done, plus Taylor-Green (the energy source) and a
      failing run (Sod at cfl 3, cells 50, 150, 250, 350 tangle in step 2:
      every thread count names cell 50). `node_corners` tested in
      `test_mesh.cpp` (a box, and a polar axis with two corners of a prism
      on one node). Benchmark: identical everywhere, 3 repeats each. ctest
      now runs each test at `OMP_NUM_THREADS=1`: at 4 jobs x 4 spinning
      threads it went from 70 s to over 10 min
- [x] Speedup at 1, 2 and 4 threads on the benchmark set in `NOTES.md`
      ("Task 29"), and Sedov 120 at order 2 estimated (Task 28: ~47 min
      serial); RSS flat on Sedov 320 with threads. Best of 2 and 4
      threads: 1.69-1.87x over the serial build, 1.57-1.72x over Task 28,
      2.3-3.4x over the reference; 4 threads within 5% of 2 on the 2D
      decks, worse on the small 1D ones. Sedov 120 ~27 min at 2 threads
      (target ~15). Sedov 320: 287 MB after 30 and 72 steps, at 2 and 4
      threads. Under outside load (a browser video) 4 threads became 2-3x
      slower than 2 (libgomp spins; `OMP_WAIT_POLICY=passive` degrades less)
- [x] Stop condition (not reached: no dump differed): if a dump differs at some thread count and 2-3
      attempts do not find why (bisect by turning loops' pragmas off one at
      a time), stop and report which loop and what was tried. Never
      rewrite the reference hashes

## Task 30 — v0.3.5 acceptance — ✅ DONE
Files: `docs/{roadmap,vv_catalog,NOTES,backlog}.md`, `README.md`.
Also changed, flagged: `scripts/make_report.py` (one OpenMP thread per
job unless `OMP_NUM_THREADS` is set, and its cost note): as documented,
its 4 jobs would each have started 4 spinning threads on this 4-thread
machine (Task 29's slowdown). Numbers in `NOTES.md`, "Task 30".
- [x] The gate as agreed in Task 26: every dump bit-identical, serially and
      at every thread count; the speedups documented; Sedov 120 at order 2
      within ~15 min, or why not (a target, not a pass/fail item: runtime
      yields to verification, Luca 2026-12-14). Benchmark on the final
      build, 1 repeat each (Task 29 ran 3): every dump identical, all 8
      decks, from the build without OpenMP and at 1, 2, 4 threads; 4
      threads now 0-12% ahead of 2 (Task 29: within 5%). Speedups in
      `NOTES.md`, Tasks 27-30. Sedov 120 at order 2: **19.5 min** at 4
      threads, 24.7 at 2, the report's dump at both (90.6 min before
      v0.3.5, 4.6x), 1.3x short of the target: the remaining cost is the Newton loop, whose
      operations bit-identity keeps; fewer iterations (a better initial
      guess) would change the results, Luca's call, not done
- [x] `make_report.py --expensive --fresh` on the final build: the tables
      unchanged, the cost of the expensive set recorded. All 146 decks and
      dumps identical to the 2026-12-14 report's (SHA-256), so the tables
      and the 11 figures are identical; gates PASS; 1 h 16 min of wall
      time, 4.3 h of CPU (was ~2.5 h)
- [x] Guderley 200 to t = 0.9 (~31 h of CPU at order 2 before v0.3.5):
      affordable now? If so, Luca decides whether it joins the family.
      Its cost is dt after the collapse, set by the hot axis prisms
      (`vv_catalog.md`, "Guderley"), which bit-identical speedups cannot
      change: a different dt there would be a physics decision of its own.
      Measured: 100 to t = 0.9 at 2 threads takes 5.8 min (order 1) and
      23.5 min (order 2), the report's dumps; at ~16x per doubling 200
      would take **~1.6 h and ~6.3 h** at 2 threads, ~8 h overnight
      (likely ~20% less at 4, not measured). Affordable; not
      run. **Decided (Luca, 2026-12-20): skipped for now**; the family
      stays 50 and 100 to t = 0.9, 200 to t = 0.6 only (`GUDERLEY_SHORT`
      and the gate's wording unchanged).

## v0.4 — p4est, AMR, MPI
Roadmap: + p4est, single-material remap, Lagrange-AMR, Euler-AMR,
thin-slab; MPI through p4est/libsc. Gate agreed in `roadmap.md` ("v0.4
gate"), setups in `decisions.md` ("v0.4 setups"), both from Task 31.
First written in Task 25 from the headings of paper Secs. 4-6; re-cut in
Task 31 from their algorithms (a CSR mesh task and a remap task added,
the AMR tasks renumbered). Still a backlog: each task gets its files,
tests and stop condition as a task prompt when it starts.

## Task 31 — Decide the v0.4 setups — ✅ DONE
Files: `docs/{decisions,roadmap,vv_catalog,backlog}.md`. No code. Read:
paper Secs. 4-6 and 7 in full (algorithms, Figs. 3-34; Fig. 20's
plateaus read off the rendered page), p4est and libsc v2.8.8's CMake and
`p8est_connectivity`/`p8est_lnodes` headers (shallow clones in the
scratchpad, not in the repo). Not read: Part II (the ALE rezoning and
the disentangler), not available.
- [x] The two open questions, settled by Luca (2026-12-20), each the
      recommended option:
  - *Remap:* single-material remap is in scope (Secs. 3.2, 3.4-3.7 and
    5.2); multi-material remap and free ALE rezoning stay out. Found
    on reading: the paper's Lagrange-AMR is really ALE-AMR (its
    conclusion says so). Refining needs an ALE step first, and
    coarsening needs Part II's disentangler, which we don't have. So
    **guarded coarsening**: a group of 8 whose repositioned cells would
    tangle stays fine.
  - *Triple point* leaves the gate (multi-material, and Euler-AMR only in
    the paper). In its place: Sod-AMR and Woodward-Colella-AMR, both
    modes, plus cylindrical Sedov on an AMR quarter plane. Spherical
    Sedov (Sec. 6.4) moves to v0.5.
- [x] Two more questions for Luca, raised by the reading, settled the same
      day:
  - *Mesh layout:* the solver hard-codes hexahedra (about 170 uses),
    while hanging nodes make polyhedra with 6-24 faces of 4-8 nodes
    (Sec. 4.2.3). So "the solver untouched" can't hold. The Mesh goes
    CSR first, on the hand-rolled mesh, with every dump bit-identical
    (Task 32 below).
  - *The hand-rolled mesh* stays as a second producer of `Mesh`: the
    Task 26 hashes, and Guderley's axis, which stays there.
- [x] p4est/libsc: v2.8.8 both, FetchContent by tag, libsc first (p4est
      then skips its submodule), `ENABLE_MPI=OFF` first, 3D only, their
      tests off; `src/forest/` the only module that includes p4est
- [x] The forest behind `Mesh`: a brick of trees, one per base cell, so
      the v0.3 mappings carry over node for node; `p8est_iterate` for
      the node numbering (`p8est_lnodes` interpolates hanging nodes
      instead of numbering them); Kidder on the forest, Guderley not
- [x] The gate's problems, meshes and bounds: `roadmap.md`, "v0.4 gate"
      (proposed). AMR parameters as the paper's (Ao2, T = 0.02, eps_T =
      1/5, 1-cell buffer, stride 10, lmax 2). Woodward-Colella's base
      is 125, from the paper's captions (its text says 250)
- [x] Ordering and the new bit-identity rule: across the switch, a cell
      by cell match by centroid to 1e-10 or traced to a discrete
      switch; threads still bit-identical; MPI ranks bit-identical to one
      rank (node gathers in global cell order); a separate forest
      reference hash file, written once
- [x] Gate wording: **agreed** by Luca (2026-12-20), as proposed. The
      factors (1.2x, 50% of the cells, 0.5x on Woodward-Colella) are
      ours; the paper gives curves, not bounds. Fixed now, before any
      run, and not changed after seeing results

Tasks:
- **Task 32 — Polyhedral `Mesh` (CSR)** — ✅ DONE (below), on the hand-rolled mesh: cell
  to nodes, cell to faces and face to nodes as flat arrays with offsets,
  first 8 nodes of a cell its octant corners in p4est order; the hex
  constants removed from hydro, limiter, gradients, timestep, bc, io and
  the driver. Test: `scripts/benchmark.py` against Task 26's hashes,
  every dump bit-identical, serially and at 1, 2 and 4 threads; speed
  measured (a slowdown is reported, not traded against bit-identity).
  Stop if a dump differs and 2-3 attempts don't find the reordered
  operation
- **Task 33 — p4est and libsc in the build** — ✅ DONE (below), single rank: FetchContent
  as decided, `C` enabled, `src/forest/` target; a smoke test that
  builds a brick forest (e.g. 3 x 2 x 1), refines one tree, balances,
  and iterates over it, checking the octant and hanging-face counts
- **Task 34 — A uniform forest as the mesh** — ✅ DONE (below): the brick of trees to
  `Mesh` (Sec. 4.2.3 with no hanging nodes), the deck's `mesh` section
  choosing the producer; every v0.3 deck but Guderley on it, matched
  to the hand-rolled runs by centroid (the rule in `decisions.md`, at
  both orders); the forest reference hashes written once
- **Task 35 — Hanging nodes** — ✅ DONE (below): a static refined patch (a deck key for
  initial refinement), Sec. 4.2.3's conversion with face- and
  edge-hanging nodes; the node average x_c with hanging nodes over all
  of the cell's nodes (Luca, 2026-12-21), checked by a linear-field test
  of the Green gradient; a uniform state at rest
  stays at rest across levels, conservation to round-off, the GCL; the
  uneven-mesh Sod of Sec. 6.1 (Fig. 17), reported
- **Task 36 — Single-material remap and indirect Euler** — ✅ DONE (below): the swept-face
  remap (Sec. 3.2, 3.4-3.7: least-squares gradients on the nodal
  stencil, Barth-Jespersen, the ALE CFL, flux correction, the
  total-energy correction) on a fixed topology, first then second
  order; indirect Euler without AMR (Lagrangian step, remap back to the
  initial mesh every step). Tests: a uniform state unchanged by a remap,
  a linear field exact at second order, conservation to round-off; Sod
  uniform 200 x 4 x 4 in Euler mode against the Lagrangian run (paper
  Fig. 19)
- **Task 37 — Refinement and coarsening** — ✅ DONE (below): Sec. 5.1's node placement
  (Alg. 1), the ALE pre-processing for refinement and Alg. 2 for
  coarsening (both through Task 36's remap), guarded coarsening, the AMR
  remap of Sec. 5.2 (first, then second order); static criteria first
  (flags by region and time). Tests: mesh volume unchanged by a refine
  and by a coarsen, to round-off; refine then coarsen gives back a
  uniform state; conservation; a refused coarsening logged
- **Task 38 — AMR criteria and Lagrange-AMR** — ✅ DONE (below): Ao2 and Adiff (Sec.
  5.3), eps_T = 1/5, the 1-cell buffer, the stride; Sod-AMR,
  Woodward-Colella-AMR and Sedov-AMR in Lagrange mode against the gate;
  the stride-10 check against no striding
- **Task 39 — Indirect Euler-AMR** — ✅ DONE (below): regridding on the Euler mesh; the
  same three problems in Euler mode against the gate
- **Task 39b — Entropy limiter for the second-order stage** — ✅ DONE
  (Luca, 2026-12-23; below): the root cause of Woodward-Colella's Euler
  failure, fixed instead of only retried. Every reference dump unchanged,
  so Task 40's rank tests start from the same hashes
- **Task 39c — The retry checks the step's own result** — ✅ DONE
  (below): a second-order step whose result has a tangled
  cell or a negative internal energy is redone at first order, like one
  that fails inside it, instead of failing the run at the next step.
  Before Task 40, so the retry is complete when MPI makes it collective.
  It fires in no gated run: every reference dump and gate number unchanged
- **Task 40 — MPI** — ✅ DONE (below): libsc with MPI (`ENABLE_MPI=ON`, the system MPI
  flagged as the one system package), the ghost layer of Sec. 4.2.2,
  node ownership, `sync_ghosts` and `global_reduce` the only MPI-aware
  layer; node gathers in global cell order; repartition after each
  regrid with families kept on one rank (Sec. 4.1.2); the Tier 3 smoke
  tests: every forest deck, AMR included, bit-identical on 1, 2, 4 ranks
- **Task 40b — The thin slab on the AMR runs (gate item 6)** — fix in;
  stop condition reached (below; Luca to decide): the regrid's AMR remap,
  not the step, parted Sod's layers (least squares through a coarser cell;
  fixed, `decisions.md`, "Remap"); item 6 is gated and holds on Sod-AMR.
  On Woodward-Colella and Sedov it fails for reasons that are not AMR's
  (SP-V's velocity factor, the remap's FCR, Woodward-Colella's own
  round-off at its spike), whose fixes change other runs. Sedov's goes to
  Task 40c (Luca, 2026-12-24), then reported; Woodward-Colella's reported
  in both modes, the FCR's fix Task 42 (Luca, 2026-12-27). Item 6 is
  gated on Sod-AMR, both modes
- **Task 40c — SP-V's velocity factor at a speed maximum (item 6 on
  Sedov)** — stop condition reached (below): one factor per part of the
  velocity gradient (along u and across it) keeps the uniform slab at
  round-off, but its bound across u is a disk, blind to direction, and
  gated numbers get worse (Saltzman, Sedov 120, Guderley, Sedov-AMR).
  Eq. 7 stays; item 6 on Sedov reported, not gated (in `amr_gate.py`,
  Luca 2026-12-27); the split kept as a non-default limiter value until
  Task 43 (Luca, 2026-12-27)
- **Task 41 — v0.4 acceptance** — ✅ DONE, gate met (below): the gate as
  agreed; the thin-slab check (v_z and the z layers at round-off) on the
  AMR runs (gated on Sod-AMR in both modes; on Sedov and Woodward-Colella
  reported, Luca's decisions in Tasks 40b and 40c; the gate passes on
  Task 40b's kept dumps, confirmed on the final build); the report
  (`make_report.py`) extended with the v0.4 tables and figures
- **Task 42 — Robust FCR coefficients (after the v0.4 acceptance; Luca,
  2026-12-27)**: our FCR coefficients (paper Eqs. 15-18, ours where the
  paper defers to [39]; `decisions.md`, "FCR") amplify round-off between a
  slab's z layers in Euler mode, AMR or not (Woodward-Colella Euler-AMR
  8.2e-6 apart, a uniform 250 x 2 x 2 Euler run 3.6e-5 at the peak;
  `NOTES.md`, "Task 40b"). Three sensitivities: the upper energy bound
  (Eq. 18) binding with a round-off margin over a weak slope, so d_c moves
  by d(margin) / slope (the wall cell as the rarefaction arrives); the
  upper bound declared failed at first order, where d jumps from ~0 to 1;
  and the loop that zeroes a cell's coefficient. Counting a margin within
  the band as the band fixed the uniform slab but made Euler-AMR worse
  (8.2e-6 to 4.6e-4): a threshold is no fix. A fix changes every Euler
  run (the gate's Euler runs and uniform comparators, ctest's Euler
  tests, `decks/sod_euler.json`), no reference dump (none is an Euler
  run). Why it matters beyond item 6: a coefficient that moves with
  round-off is a robustness risk once v0.5 runs Euler mode on 3D flows.
  Its go/no-go and stop condition are set when it starts; item 6 on
  Woodward-Colella Euler-AMR gated again if it holds — ✅ DONE (below):
  two coefficients per face, the first candidate; the go/no-go met, and
  item 6 gated on Woodward-Colella Euler-AMR (2.4e-12, 8.2e-6 before)
- **Task 43 — The velocity gradient's part across V_c at a speed maximum
  (after the v0.4 acceptance; Luca, 2026-12-27)**: SP-V (paper Eq. 7)
  scales the whole velocity gradient by one factor, bounded only along
  u = V_c / |V_c|. At a cell that is the fastest of its stencil that
  factor is about 0, so the hoop strain of a radial flow is dropped there
  too: Task 40c's split, which kept it, had Sedov 30 and 60's L1 40% and
  22% lower (1.043e-1 to 6.190e-2, 4.842e-2 to 3.762e-2), and SP-V's
  factor amplifies round-off across a slab's layers (item 6 on Sedov,
  reported since Task 40c). It matters for implosions (Kidder, Guderley)
  and for v0.5's spherical Sedov, with hoop strain in two directions. From
  Task 40c (`NOTES.md`): the split's bound across u is a disk, blind to
  direction, so at the foot of a shock into gas at rest (u a near-rest
  fallback, or a velocity just set moving) it passes the part across u
  nearly unlimited: Saltzman, Sedov 120, Guderley and Sedov-AMR got
  worse, the entropy limiter fired far more (Saltzman 50: 632
  cell-stages, none with SP-V), and Sedov-AMR grew an odd-even mode in z
  of its own at near-rest cells. First candidate, untried: a bound that
  keeps the direction, each corner's part across u, along its own
  direction e, within the controls' range of V' . e (V_c's included; per
  corner, rotation-invariant), which restores Barth-Jespersen's property
  across u. Screen each candidate in minutes before the ~3.3 h
  re-validation: Saltzman 50 (its L1 and entropy-limiter count), Sedov
  30, Guderley 50, the uniform 60 x 60 x 4 slab and ctest's 10 x 10 x 2.
  It starts from the split's code (`"sp-v-split"`, kept for it) and ends
  by adopting a limiter (Luca's decision, with the reference hashes) or
  removing the split, as Task 24b removed the MM limiter. Its go/no-go and
  stop condition are set when it starts — stop condition reached (below):
  the per-corner bound along each corner's direction, with mirror images
  at symmetry faces and Eq. 7 near rest, holds the slab and makes Saltzman
  and Sedov 30-60 more accurate, but Sedov 120 39% less and Sedov-AMR over
  its bound (1.324x). The split removed; Eq. 7 stays, item 6 on Sedov
  reported
- **Task 44 — Decide the v0.5 setups (Luca, 2026-12-29)**: a planning
  task as Task 31 was for v0.4, no code. Propose, for Luca's agreement,
  v0.5's gate (DoD item 2: Guderley or Kidder verified in 3D on
  cylindrical geometry; the paper's spherical Sedov on its eighth sphere,
  Sec. 6.4, Figs. 3 and 27-29), the setups (meshes, resolutions, oracles,
  bounds, cost on this machine) and the task breakdown. Read: paper Sec.
  6.4 and the eighth-sphere mesh (Sec. 4, Fig. 3: refined to level 3 at t
  = 0, 64 or 256 cells per great circle), and what v0.3/v0.4 already
  verify in 2D. To settle there: whether item 6's symmetry check (thin
  slab, Tasks 40b-43) has a 3D counterpart and is gated under SP-V, whose
  layer round-off amplification stays reported (Task 43); and how Euler
  mode's FCR (Task 42) is checked on a 3D flow. Known limits carried in:
  the paper's own SP-V caveat at mesh-block junctions (Sec. 2.3, Part
  II's spherical implosion), Guderley's polar axis on the structured mesh
  only (`benchmark.py`) — ✅ DONE (below): the four questions settled by
  Luca, the gate agreed (`roadmap.md`), Tasks 45-52 there
- **Task 36b — exact swept-region centroids (optional, not scheduled;
  Luca, 2026-12-21)**: only if Task 39's Euler-AMR comes out clearly more
  diffusive than the paper's (its Fig. 20 plateau ~4.9%), or a regrid's
  remap needs many substeps. Replace Sec. 3.3's surrogate prisms with the
  true first moment of each swept region (its bilinear sides by quadrature):
  exact for linear fields, and the per-remap move cap rises from ~h/6 (the
  surrogate's tetrahedron) to the convexity limit, so fewer substeps and
  less diffusion. Costs: the centroid can leave the donor, so the
  reconstruction there is no longer bounded by Barth-Jespersen and the FCR
  bounds more; and it departs from the paper. Run as an A/B on the same
  decks (Sod Euler 200 x 4 x 4, the Euler-AMR gate decks): L1 and substeps,
  surrogates against exact centroids. Why it was deferred: the
  second-order Euler Sod is already within 5% of Lagrange (`vv_catalog.md`,
  "Sod in Euler mode"), and the Euler-AMR gate compares against our own
  uniform Euler run with the same remap

## Task 37 — Refinement and coarsening — ✅ DONE
Files: `src/amr/{amr.hpp,amr.cpp,CMakeLists.txt}` (new), `src/CMakeLists.txt`,
`src/forest/forest.{hpp,cpp}`, `src/remap/remap.{hpp,cpp}`,
`src/io/deck.{hpp,cpp}`, `src/app/{driver.hpp,driver.cpp,CMakeLists.txt}`,
`tests/unit/test_amr.cpp` (new), `tests/unit/{test_forest,test_driver}.cpp`,
`tests/unit/CMakeLists.txt`, `docs/{decisions,deck_format,NOTES,vv_catalog,backlog}.md`,
`README.md`. The hydro step is not touched, and the remap's arithmetic is
not changed (its limited gradients moved into a function `reconstruct`
shares): every reference dump unchanged (`benchmark.py`, both producers),
and the Euler Sod dumps identical to Task 36's build at both remap orders.
- [x] `Forest`: copyable (a deep copy sharing the connectivity), so a
      regrid adapts a trial copy; `adapt(flags)`: refine, coarsen whole
      families, balance, and each new leaf's ancestry; `ForestMesh` gains
      each cell's origin and each node's lattice point
- [x] `amr::regrid` (module `src/amr/`): Alg. 2 for coarsening, item 3
      extended to every face whose node set changes (our choice: Eq. 23
      fails on any face whose p*_f moves while it has an edge-hanging node
      off its midpoint), one swept-face remap (Task 36) to the preprocessed
      positions, Alg. 1's positions on the new mesh, guarded coarsening
      (a family refused if its coarse cell, or a cell its Alg. 2 moved, is
      not star-shaped about its volume centroid; redone without it), and
      Sec. 5.2's AMR remap at first or second order (Eq. 25 sums; Eq. 24
      with Eq. 11 on the parent's limited gradients; Eq. 26's energy
      correction). Our choice: a refined cell whose second-order children
      leave the old density or internal-energy range over C(P(c)) takes
      the first-order values. New nodes' V_p: the parent's corner mean.
      Choices in `decisions.md`, "AMR"
- [x] Static criteria (deck `amr`: `stride`, `remap_order`, `regions` with
      a level and a time window); the driver regrids every `stride` steps
      in Lagrange mode, rebuilds the step topology, logs each refused
      coarsening, and sums the regrids in the summary line. Euler-AMR is a
      deck error (Task 39); probing an AMR run is refused
- [x] Tests (`test_amr.cpp`, 8 cases): cell validity; a regrid that changes
      nothing touches nothing; **the mesh volume unchanged** by a mixed
      regrid (one family coarsened, 60 cells refined, 30 nodes moved by
      the preprocessing) of a distorted three-level mesh, to 1e-14, and each
      new cell's volume that of what it replaced (a uniform state stays
      uniform to 1e-13, both orders); **conservation** of mass, momentum and
      total energy to 1e-13 on a smooth state, both orders, internal energy
      positive; **refine then coarsen gives back** the mesh bit for bit and
      the state to 1e-14 (no node moves either way), a linear V_p linear at
      the new nodes; second-order refinement follows a linear density to
      1e-12, first order flat; **a refused coarsening** (a family bent through
      200 degrees, whose straight coarse cell is inverted) leaves mesh and
      state unchanged, counted. `test_forest.cpp`: `adapt`'s ancestry, the
      balance's refinements, an incomplete family kept, copies independent.
      `test_driver.cpp`: the `amr` block; a uniform state at rest refined
      and coarsened back by time windows stays uniform and at rest to 1e-13
      at both orders; Sod 100 x 2 x 2 with walls and static regions (22
      regrids) conserves mass and energy to 1e-13, stays 1D, back on 100
      columns, L1 5.39e-3 (7.16e-3 without AMR); an AMR deck in the
      thread-count test. ctest 179 green
- **Changed from the plan, flagged:** item 3 extended beyond the refined
  cell's faces (above). "Refine then coarsen gives back a uniform state" is
  tested more strongly: any smooth state comes back to round-off, as long as
  nothing moves between the two regrids.
- Stop condition: if the volume or conservation test is not green after
  2-3 genuine attempts, stop and report where it diverges.

## Task 36 — Single-material remap and indirect Euler — ✅ DONE
Files: `src/remap/{remap.hpp,remap.cpp,CMakeLists.txt}` (new),
`src/CMakeLists.txt`, `src/io/deck.{hpp,cpp}`,
`src/app/{driver.hpp,driver.cpp,CMakeLists.txt}`, `decks/sod_euler.json`
(new), `tests/unit/test_remap.cpp` (new), `tests/unit/test_driver.cpp`,
`tests/unit/CMakeLists.txt`, `scripts/plot_sod_euler.py` (new),
`docs/figures/profiles_sod_euler.png` (new),
`docs/{decisions,deck_format,NOTES,vv_catalog,backlog}.md`, `README.md`.
The hydro step is not touched: every Lagrangian dump stays bit-identical
(`benchmark.py`, both producers).
- [x] `remap` module (links `mesh`, `hydro`, `bc`): the swept-face remap of
      paper Sec. 3.2 and 3.4-3.7 with one material, from a state on its
      (Lagrangian) mesh onto other positions of the same nodes. Each face
      split into the triangles (p, p+, p*_f) of Eq. 5; the signed volume
      each sweeps; upwind donor (Eq. 10); surrogate prisms toward the
      donor's volume centroid (Sec. 3.3, one material); m, mV, m eps and
      m |V|^2 / 2 remapped (Sec. 3.4), the total energy from the last two
      (Eq. 17). Second order: least-squares gradients of the per-volume
      values on the nodal stencil C(P(c)), Barth-Jespersen at c's nodes,
      Eq. 11's centroid term; flux-corrected (Sec. 3.6) on density and on
      the corrected internal energy (Eq. 18), the coefficients per face so
      the correction stays conservative. Sub-stepping when a swept volume
      leaves no surrogate prism (the ALE CFL, Sec. 3.5). Our choices in
      `decisions.md`, "Remap", among them **ghost images at walls** in the
      gradients (the open question of v0.4's setups, settled by
      measurement: without them Sod's columns drift 6.5e-3 apart)
- [x] Indirect Euler (deck `ale.mode = "euler"`): a Lagrangian step of
      the deck's scheme, then the remap back to the initial mesh, every
      step; `ale.remap_order` 1 or 2. No piston (a deck error). The run's
      summary line counts the remaps and the FCR's limited faces
- [x] Tests (`test_remap.cpp`, 10 cases): swept volumes of a moved face and
      their sum over each cell equal to its volume change (1e-14 V); the
      volume centroids; least-squares gradients exact for linear fields
      (distorted three-level mesh, walls, thin slab) and 1D at walls with
      the ghost images (0.1 transverse without); a uniform moving state
      unchanged at both orders (closed and open boxes); mass, momentum and
      total energy conserved to 1e-14 at both orders, the second order
      within the FCR bounds and the FCR acting on a cell-scale wave; a
      linear field's error ratio 1.9 (order 1) and 3.6 (order 2) when
      delta halves; an outflow face losing what it sweeps; sub-stepping
      (4 substeps on a 0.45-cell move). `test_driver.cpp`: the `ale`
      block; Sod 100 x 2 x 2 in Euler mode at both remap orders (back on
      the initial mesh bit for bit, 1D, mass and energy conserved, the
      paper's ordering of the L1s); Euler in the thread-count test
- [x] Sod 200 x 4 x 4 in Euler mode against the Lagrangian run (paper Fig.
      19), order-2 hydro: L1 3.528e-3 (Lagrange), 9.694e-3 (remap order
      1), 3.710e-3 (remap order 2), the flow 1D to 2e-13
      (`vv_catalog.md`, "Sod in Euler mode"; `scripts/plot_sod_euler.py`)
- [x] Bit-identity: every structured and forest reference dump unchanged
      (`benchmark.py`); an Euler dump identical at 1, 2 and 4 threads and
      from the build without OpenMP. ctest 167 green
- **Changed from the plan, flagged:** "a linear field exact at second
  order" cannot hold with the paper's surrogate prisms. A swept region is
  replaced by a prism of the same volume inside the donor (Sec. 3.3), so
  Eq. 11 evaluates the reconstruction at the surrogate's centroid, not the
  swept region's; they differ by O(delta) for a displacement delta. What
  is exact is the reconstruction (least-squares gradients of a linear
  field); the remap of a linear field is second order in delta (error
  ratio ~4 when delta halves, ~2 at first order). Tested that way.
- Stop condition: if the uniform-state or conservation test is not green
  after 2-3 genuine attempts, stop and report where it diverges.

## Task 35 — Hanging nodes — ✅ DONE
Files: `src/forest/forest.{hpp,cpp}`, `src/mesh/mesh.{hpp,cpp}`,
`src/timestep/timestep.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`,
`src/app/{driver.hpp,driver.cpp}`, `decks/sod_uneven.json` (new),
`tests/unit/{test_forest,test_driver}.cpp`, `tests/unit/test_hanging.cpp`
(new), `tests/unit/mesh_checks.hpp`, `tests/unit/CMakeLists.txt` (flagged:
the new test file), `scripts/plot_sod_uneven.py` (new),
`docs/figures/profiles_sod_uneven.png` (new),
`docs/{decisions,deck_format,NOTES,vv_catalog,backlog}.md`, `README.md`.
- [x] `Forest::mesh` with hanging nodes (Sec. 4.2.3): leaves and nodes
      found by their lattice points (a brick's trees share one
      orientation), every node a corner of some leaf, numbered by the first
      pass as before; a cell's nodes are its 8 corners in p4est's order,
      then the hanging ones at its edge midpoints (p4est's edge order) and
      face centers, the paper's augmented cell (Fig. 6) without its unused
      nodes; a side against four finer leaves is four quads, otherwise one
      polygon of 4-8 nodes. Faces matched across cells by axis and center.
      `ForestMesh::node_hanging`. Throws on a forest not 2:1 balanced. The
      uniform forest's mesh is unchanged, bit for bit
- [x] `Forest::refine(spec, level_at)` (by the mapped center of each
      leaf) and the deck key `mesh.refine` (boxes and levels, forest
      only), then a 2:1 balance; nodes inside a tree placed by the box's
      mapping (`mesh::structured_position`, fractional lattice points)
- [x] `Mesh::cell_face_side` (the octant side of each cell face), so
      lambda_c sums a split side's four parts; on hexes the same
      arithmetic, so every v0.3 dump unchanged
- [x] x_c over all of a cell's nodes, as decided (Luca, 2026-12-21). The
      linear-field test (`test_hanging.cpp`): nodal values of a linear
      field give the exact Green gradient in every cell of a distorted
      three-level mesh, and the reconstruction about x_c gives the field at
      every corner. Passes. **Reported, not a failure of that test:** on a
      1D flow the hanging nodes are invisible at order 1 but not at order 2,
      through x_c alone (NOTES.md, "Task 35"; decisions.md)
- [x] Tests (`test_hanging.cpp`, on a distorted mesh of levels 0-2 and a
      polar annulus patch): a uniform state at rest stays at rest at both
      orders; forces balance at every interior node, hanging ones included
      (momentum), at both orders; a closed box conserves mass exactly and
      energy and volume to 1e-13 over 50 steps at both orders; n_cp =
      dV_c/dx_p at every corner (the GCL); lambda_c of a cube with split
      sides is its edge. `test_forest.cpp`: the paper's Fig. 4 counted by
      hand (11 cells, 37 nodes, 9 hanging, 50 faces; the coarse neighbors'
      9 faces, 5 of 4 nodes and 4 of 5), a level-2 patch on uniform, graded
      and polar boxes, a forest refined everywhere against the finer
      structured mesh, refinement by position. ctest 155 green
- [x] Sec. 6.1, the uneven-mesh Sod (Fig. 17), reported: `decks/sod_uneven.json`
      (x >= 0.6 refined once). Equal to its twin without hanging nodes
      (the same 2x jump by `x_segments`) to 3e-13 at order 1 (ctest); the
      paper's up-shoot where the material from x = 0.6 sits (x = 0.733),
      +2.0% (order 1) and +2.2% (order 2) above the exact plateau
      (`vv_catalog.md`, `scripts/plot_sod_uneven.py`)
- [x] Bit-identity: the structured producer against Task 26's hashes and
      the forest against its Task 34 reference (`benchmark.py`), see
      `NOTES.md`, "Task 35"

## Task 34 — A uniform forest as the mesh — ✅ DONE
Files: `src/forest/*`, `src/mesh/mesh.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`,
`src/app/{driver.hpp,driver.cpp,CMakeLists.txt}`, `decks/**` (all but
Guderley's), `tests/unit/{test_forest,test_driver,test_mesh}.cpp`,
`tests/unit/mesh_checks.hpp` (new, the mesh invariants moved out of
`test_mesh.cpp` to share them), `tests/reference_dumps/forest/hashes.json`
(new), `scripts/{benchmark,convergence,make_report,plot_kidder,plot_taylor_green}.py`,
`docs/{decisions,deck_format,NOTES,backlog}.md`, `README.md`.
- [x] `Forest::mesh(spec)` (Sec. 4.2.3, no hanging nodes): cells in
      p4est's leaf order, 8 corners in p4est's order, 6 faces -x..+z,
      nodes and faces numbered as a loop over the cells first reaches
      them (the paper's first pass), each face owned by the lower cell;
      node positions from `mesh::structured_node_position`, factored out
      of the generator, so both producers' nodes are bit-identical.
      Returns `ForestMesh` (the mesh, each cell's tree and level). Throws
      on refined leaves, a polar axis, or a box not the brick's
- [x] `mesh.producer` (`"structured"` default, `"forest"`); a forest on a
      polar axis is a deck error. Every deck but Guderley's on the forest
- [x] Tests: the forest mesh equals the generator's renumbered (nodes bit
      for bit, cells as corner sets; uniform, graded, polar), the mesh
      invariants and closed cells, the numbering rules, p4est's cell
      order on 2 x 2 x 1, the rejections; a face-orientation mutation
      fails 59 checks. Tests that read structured positions (Sod's 1D
      check, Saltzman's rows, Sedov's and Kidder's mirrors, Kidder's
      surfaces, the failing-run cell) map them through a centroid match.
      ctest 141 green
- [x] Across the switch, both orders, matched by centroid (ctest,
      "producers: ..."): Sod, Saltzman, Kidder 10, Taylor-Green, Sedov
      30, LeBlanc layer 225 within 2e-11 in density; Noh order 2 9e-14.
      **Noh order 1, 1.2e-9**, traced with `--probe` to a discrete
      switch: a cold cell's eps one ulp above zero on one producer, one
      below (clamped) on the other, so a sound speed of 8e-9 against 0
      (`NOTES.md`, "Task 34"); held at 1e-8. The same step counts
      everywhere
- [x] Forest reference hashes written once (1 thread, 3 repeats); the
      forest bit-identical at 2 and 4 threads and from `build-serial`;
      the structured producer still identical to Task 26's hashes
- [x] `make_report.py --expensive --fresh` on the forest decks (Guderley
      on the structured mesh): every table identical to the 2026-12-20
      report, digit for digit, gates PASS; the only differences are three
      full-precision notes (LeBlanc 900's shock, Kidder 40's entropy) in
      the 13th-14th digit. 1 h 36 min wall, 4.8 h CPU (Task 30: 1 h 16 min;
      plus Taylor-Green 160 rerun on the structured mesh for its figure)
- Found: a 1D brick (n x 1 x 1) numbers its cells in the structured
  order; the forest is as fast as the structured mesh at 1 thread
  (within 5%)

## Task 33 — p4est and libsc in the build — ✅ DONE
Files: `CMakeLists.txt`, `src/CMakeLists.txt`, `src/forest/*` (new),
`tests/unit/{CMakeLists.txt,test_forest.cpp}`,
`docs/{SETUP,NOTES,backlog}.md`, `README.md`.
- [x] libsc then p4est, both v2.8.8 by `FetchContent`, as decided: p4est
      finds `SC::SC` and skips its submodule; `enable_p8est` on,
      `enable_p6est` off; tests and examples off; `SC_ENABLE_MPI` from
      `ENABLE_MPI` (OFF); jansson kept off with
      `CMAKE_DISABLE_FIND_PACKAGE_jansson`; the system zlib found. The
      project enables `C`
- [x] `src/forest/` (target `forest`, links `P4EST::P4EST` privately; its
      header declares p4est's structs, includes none of its headers):
      `Forest(nx, ny, nz)` on a non-periodic brick, `tree_at(i, j, k)`,
      `refine_tree(tree, level)`, `balance()` (faces, edges and corners),
      `is_balanced()`, `leaves_per_level()` and `count_faces()` from
      `p8est_iterate`. p4est's logging down to errors, once. It does not
      link `mesh` yet: producing a `Mesh` is Task 34
- [x] Smoke test (`test_forest.cpp`): a 3 x 2 x 1 brick, the corner tree
      refined to level 2, balanced; leaves 6 -> 69 -> 90 (2, 24, 64 per
      level), faces boundary/conforming/hanging 22/7/0 at level 0 and
      112/189/10 after balance. Every count worked out by hand first and
      matched on the first run. ctest 131 green
- [x] `benchmark.py` once at 1 thread: all 8 dumps identical to Task
      26's reference (the solver's targets don't link `forest`)
- Found: a brick's trees are numbered in Morton order over (i, j, k)
  (`NOTES.md`), so `tree_at` is the way from a brick position to a tree

## Task 32 — Polyhedral `Mesh` (CSR) — ✅ DONE
Files: `src/mesh/mesh.{hpp,cpp}`, `src/hydro/*`, `src/timestep/*`,
`src/bc/bc.{hpp,cpp}`, `src/io/{deck,dump}.cpp`, `src/app/driver.cpp`,
`tests/unit/test_{mesh,hydro,gradients,limiter,timestep,driver}.cpp`,
`docs/{decisions,NOTES,backlog}.md`, `README.md`. The test files changed
with the interface (no test's expected value changed). Two test cases
were added to `test_mesh.cpp`: the generator's CSR layout, and Eq. 5 on a
triangle and a pentagon.
- [x] `Mesh` as flat arrays with offsets: cell to nodes (corners g),
      cell to faces (cell faces j), cell face to its corners (face
      corners e), face to nodes. `kNodesPerCell`, `kFacesPerCell`,
      `kNodesPerFace`, `kHexFaceNodes` and `kFaceCornersPerCell` removed.
      `kNumSides` (6 domain sides) for `BoundarySet` and the deck, and
      `kMaxCellNodes` (26) for per-cell stack buffers, checked by
      `node_corners`. `CellFaceVectors`/`CornerValues` became the flat
      `FaceVectors`/`FaceCornerValues`, and `CornerState` and the corner
      forces became per corner. `face_area_vectors` works for any N_f
      (tested on N_f = 3 and 5)
- [x] `benchmark.py`: every dump bit-identical to Task 26's reference,
      all 8 decks, 3 rounds, from the build without OpenMP and at 1, 2
      and 4 threads (96 runs, all identical); ctest 128 green
- [x] Speed measured against the previous commit, interleaved (outside
      load ~1 core): order-2 decks 5-11% faster, first-order Sod/Noh
      about even (noh_200_o1 at 2 threads 10% slower, 2 s; `NOTES.md`)
- [x] **Deviation, flagged:** the generator's corners keep their order,
      not p4est's. In p4est's order the dumps differ: four sums run over
      a cell's corners in storage order. The forest will store p4est's
      order. `decisions.md`, "Mesh layout", has the reasoning
- [x] Follow-up (Luca, 2026-12-21): a test that the steps don't depend on
      the order of a cell's corners (`test_hydro.cpp`): the distorted mesh
      in both orders, 5 steps at each order, the states equal to 1e-12.
      A planted hex-order assumption in `corner_forces` fails it (240 of
      391 checks). With p4est's order on Sod, Noh and Kidder the dumps
      differ by at most 4e-13 relative, with the same step counts
      (`NOTES.md`)

## Task 38 — AMR criteria and Lagrange-AMR — ✅ DONE
Files: `src/amr/{criteria.hpp,criteria.cpp}` (new), `src/amr/{amr.hpp,amr.cpp,CMakeLists.txt}`,
`src/remap/remap.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`, `src/app/driver.{hpp,cpp}`,
`decks/amr/` (new: `sod_amr`, `sod_200`, `woodward_colella_{amr,500,125}`,
`sedov_amr`), `scripts/amr_gate.py` (new), `tests/unit/test_criteria.cpp`
(new), `tests/unit/{test_amr,test_remap,test_driver}.cpp`,
`tests/unit/CMakeLists.txt`, `docs/{decisions,deck_format,NOTES,vv_catalog,roadmap,backlog}.md`,
`README.md`. Every reference dump unchanged (`benchmark.py`, both
producers), the Euler and static-AMR Sod dumps identical to Task 37's build.
- [x] Criteria (`amr::indicator`): Adiff (Eqs. 29-30) and Ao2 (Eqs. 31-32,
      the remap's least-squares and the hydro's Green gradients, neither
      limited), Eq. 31's sign read so that a linear field gives zero (the
      printed one gives twice the difference: a typo); reference values
      phi_c for density and pressure, the sound speed for the velocity
- [x] Flags (`amr::flags`): T, eps_T, Eq. 27's motion condition, a buffer
      of node neighborhoods, lmax; deck `amr.criterion` (in place of
      `amr.regions`); an initial adaptation at t = 0 (the open item of
      "v0.4 setups"): Sod-AMR's L1 2.6x the uniform run's without it
- [x] Regrid fixes the criterion needed: simultaneous refinement of a cell
      and its finer neighbor; unmoved faces sweep exactly zero; untouched
      kept cells not checked, and a regrid held off cells the flow left
      non-star (Sedov's center). Sedov's spike a line source along z
- [x] Gate (`scripts/amr_gate.py`), items 1-4 in Lagrange mode, **all
      pass**: conservation to 6.9e-15 across every regrid; Sod-AMR L1
      1.035x the uniform 200 x 4 x 4 with at most 757 of 3200 cells;
      Woodward-Colella's reference spike at 0.7640, AMR L1 0.116x the
      uniform 125's with at most 1441 cells; Sedov-AMR shock 0.9992, L1
      0.973x v0.3's uniform 120. The stride check: no striding 4.7% worse on
      Sod (reported). Adiff at 0.05 reported on all three
- [x] Tests: 10 new cases (ctest 189 green), the Ao2 deck in the
      thread-count test
- **Open, flagged for Task 41:** the AMR runs are not 1D to round-off (gate
  item 6): |v_z| up to 3e-5, z layers up to 6e-6 apart. Created by a hydro
  step on the criterion's meshes, not by the regrids (`NOTES.md`, "Task
  38", with the trace so far)
- **Not done:** Sedov-AMR's runtime against the uniform 120's 19.5 min
  (reported in the gate) was not measured on a quiet machine

## Task 39 — Indirect Euler-AMR — ✅ DONE
Files: `src/app/driver.{hpp,cpp}`, `src/io/deck.{hpp,cpp}`,
`src/hydro/hydro.{hpp,cpp}`, `scripts/amr_gate.py`,
`tests/unit/{test_driver,test_hydro}.cpp`,
`docs/{decisions,deck_format,NOTES,vv_catalog,roadmap,backlog}.md`, `README.md`.
The regrid and remap modules are not touched. **Flagged:** the hydro
module only gains an exception type, `NumericalFailure` (a
`std::runtime_error`), thrown in place of `std::runtime_error` for its
three numerical failures, so that the failure policy retries only those. Every reference dump
unchanged (`benchmark.py`, both producers); the Euler-AMR Sod gate dump is
identical from the build before the failure policy and after.
- [x] Euler-AMR: the deck's `amr` block allowed with `ale.mode = "euler"`.
      The regrid follows the step's remap (paper Sec. 5.4), and the
      regridded mesh, with Alg. 1's positions, becomes the mesh every later
      step remaps back to, its remap stencils rebuilt. On the regular
      Euler mesh item 3 moves nothing and the guard never acts. Alg. 2 can
      move a node by an ulp (the forest's lattice formula against corner
      means), which runs a round-off preprocessing remap. Left as is
      (`decisions.md`, "AMR", "Indirect Euler-AMR")
- [x] **Numerical failure policy** (Luca, 2026-12-22): a second-order step
      whose numbers fail (`NumericalFailure`: a tangled cell, a negative
      internal energy, Newton) is redone at first order from the same state and dt; the
      retry's result checked at once; logged, counted in the summary line
      ("N steps redone at first order", only when N > 0). Needed by
      Woodward-Colella in Euler mode, which without it stops at the blast
      waves' collision on every mesh tried (125, 500 x 4 x 4, both
      Euler-AMR runs): the second-order step cools the last cold cell
      between the fronts to a negative internal energy (`decisions.md`,
      "Numerical failure policy")
- [x] Gate (`scripts/amr_gate.py --modes euler`, Euler runs as variants of
      `decks/amr/`), items 1-3 in Euler mode, **all pass**: conservation to
      7.9e-15 across every regrid; Sod Euler-AMR L1 1.101x the uniform
      200 x 4 x 4 Euler run's with at most 855 of 3200 cells, the uniform
      Euler L1 1.052x the Lagrangian (Fig. 19); Woodward-Colella Euler-AMR
      L1 0.395x the uniform 125 Euler run's, 10.9x Lagrange-AMR's (one step
      redone at first order in each run). Sedov Euler-AMR reported: shock
      0.9906, L1 5.7x the uniform Lagrangian 120's. No striding 5% better on
      Sod (Lagrange-AMR: 4.7% worse). `vv_catalog.md`, "Euler-AMR against
      the v0.4 gate"
- [x] Tests (ctest 191 green): `test_driver.cpp`: the `amr` block parsed in
      Euler mode; Sod Euler-AMR by Ao2 at half the gate's size, walls at the
      ends, against the uniform 100 x 4 x 4 Euler run (L1 1.07x, at most 732
      of 1600 cells, whole-run conservation to 1e-13, every node on the
      finest lattice); the failure policy (Woodward-Colella 125 in Euler
      mode reaching t_end with its one retried step and conserving; Sod at
      CFL 6 failing at both orders with both errors); an Euler-AMR deck in
      the thread-count test. `test_hydro.cpp`: a negative internal energy
      throws `NumericalFailure`. The pressure-law test (a boundary law past
      its domain still fails the step, not retried) unchanged and green
- **Open, flagged for Task 41:** the Euler-AMR runs are further from 1D
  than Lagrange-AMR's (z layers up to 3e-4 apart in density on Sedov and
  Woodward-Colella, 3.3e-5 on Sod). New clue: on Sod-AMR the transverse
  velocity appears in the **first hydro step after a regrid** (2e-15 to
  7.6e-5 at step 31, after the regrid at step 30; again at step 91).
  Task 38's step 191 also comes right after a regrid (`NOTES.md`, "Task 39")
- **Not done:** Task 36b (exact swept-region centroids) stays unscheduled.
  Its trigger was Euler-AMR "clearly more diffusive than the paper's (Fig.
  20 plateau ~4.9%)". Ours is 1.09% on the paper's metric (normalization
  uncertain) and within 1.1x of our uniform Euler run, and on the Euler
  mesh the regrids need almost no preprocessing remap (3 on Sod, 6 on
  Sedov, all of round-off moves)

## Task 39b — Entropy limiter for the second-order stage — ✅ DONE
Decided by Luca (2026-12-23): a validation test that exposes a problematic
behaviour needs a fix that guarantees it cannot happen and hurts no other
test; Task 39's first-order retry got Woodward-Colella's Euler runs through
but left the cause in place. The investigation, with the trace, the options
tried and the screen below, is in `NOTES.md`, "After Task 39: why
Woodward-Colella fails in Euler mode".

The cause: a cold cell between two converging smeared fronts (Euler mode)
keeps most of its velocity gradient (chi_V up to 0.85: its neighbors'
velocities span a wide range), a gradient taken from the first-order solve's
nodal velocities, while the second-order solve moves its nodes much more
slowly. Its reconstructed corner velocities overshoot its nodes, its corner
pressures go negative, and the impedance term of the stage drains its
internal energy about 100x faster than the pdV work heats it, until it is
negative. The paper's acoustic Z would drain 10x less (probably why its runs
do not fail), but is zero in gas at P = 0 (Noh collapses with it).

Files: `src/hydro/scheme.{hpp,cpp}`, `src/hydro/hydro.{hpp,cpp}` (the
helper, `cell_energy_rate`), `src/app/driver.{hpp,cpp}`,
`scripts/amr_gate.py`, `tests/unit/{test_hydro,test_driver}.cpp`,
`docs/{decisions,NOTES,vv_catalog,roadmap,backlog}.md`, `README.md`.
`tests/reference_dumps/` untouched: no reference dump changed.
- [x] The limiter: `cell_energy_rate` (hydro) gives W_c and D_c;
      `limit_entropy` (scheme) sets every flagged cell's corner velocities
      to V_c (the values chi_V = 0 gives; its corner pressures kept), redoes
      the nodal solve and the impedances, and repeats until no cell is
      added; `second_order_fluxes` calls it after the second-order solve.
      The guarantee holds in floating point: a limited cell's D_c is a sum
      of terms Z_e S_e ((V_p - V_c) . n_e)^2 >= 0 (its jump is exactly the
      negated flux), so no cell is added twice and the loop ends.
      Deterministic: each cell's sums in its face-corner order, an integer
      count. **Flagged, our choice: with SP-V only.** With `"limiter":
      "none"` (chi_V = 1 everywhere) it changed a gated v0.2 number:
      Taylor-Green at 40 x 40, L1 8.083e-3 to 7.911e-3. The vortex is
      nearly divergence-free, so W_c ~ 0 and the test becomes D_c < 0,
      which a smooth second-order flow meets in many cells (5316
      cell-stages at 40, 107916 at 80). The unlimited scheme is there for
      that smooth test (`decisions.md`, *Entropy limiter*)
- [x] The count: `RunResult::entropy_limited` (cell-stages of the steps
      kept), the summary line as specified, read by `amr_gate.py` (its
      "Entropy limiter" section). The retry stays; a gate run that needs
      it is now reported as FAIL (not gated)
- [x] `decisions.md`: "Second-order extension", *Entropy limiter* (the
      criterion ours; why D_c < -|W_c|; SP-V only; where it fires), and
      "Numerical failure policy", *A safety net since Task 39b*
- [x] Tests (ctest 193 green). `test_hydro.cpp`: the guarantee on a
      constructed stage (Woodward-Colella's failing cell idealized, 5 x 1 x
      1 unit cells in a closed box: D_c -1.25 against W_c 7.9e-3 before;
      after, exactly that cell limited, its corner pressures kept, D_c >= 0
      and W_c + D_c > 0, D_c >= -|W_c| in every cell, the forces balanced
      at every node to 1e-13; `second_order_fluxes` the same; a step counts
      2 cell-stages and conserves energy to 1e-14). `test_driver.cpp`:
      Woodward-Colella 125 in Euler mode reaches t_end with no step redone,
      12 cell-stages limited (both stages of steps 405-410), conserving to
      1e-13; the failure-policy test's new trigger, Woodward-Colella 125
      unlimited at CFL 1.5 to t = 0.001 (steps 1 and 2 redone: a tangled
      cell, then a negative internal energy; at first order it passes); the
      thread-count test with Woodward-Colella 125 in Euler mode to t =
      0.026 (12 cell-stages)
- [x] Bit-identity: `benchmark.py`, both producers: **every dump
      identical**, Guderley 50 and Sedov 60 included (the limiter acts
      there on round-off only: 17 cell-stages on Guderley 50 to t = 0.9, 3
      on Sedov 60, every dump unchanged). Nothing to re-baseline
- [x] Re-validation. `amr_gate.py`, both modes: **every gated item
      passes, and no run redoes a step**. The limiter fires on
      Woodward-Colella (Euler: 12 cell-stages on the uniform 125, 192 on
      each Euler-AMR run; Lagrange: 1 on the uniform 125, 32 on the 500 x 4
      x 4 reference, 96 on Ao2, 48 on Adiff) and on Sedov Lagrange-AMR (8).
      Every other dump is bit-identical to Tasks 38 and 39's. The gated
      Woodward-Colella Euler-AMR ratio moved 0.395x to 0.396x (L1 9.939e-2
      to 9.958e-2, the experiment's value); the Lagrange-AMR one held at
      0.116x (L1 9.109e-3 to 9.120e-3); every other gated number held to
      its printed digits. `convergence.py`, every family at both orders:
      **both gates pass, and every number of both tables holds to its
      printed digits**, no step redone. The limiter fires at order 2
      only: Saltzman 100 and 200 (186, 2466 cell-stages; L1 2e-5 lower,
      relative), Guderley 50, 100 and 200 (17, 94, 6; only 100's dumps
      change, L1 at 0.6 +3e-5 relative, shock held), Sedov 60 and 120 (3,
      5; no change). The meshes not screened before: Sod and Noh 100 and
      200, Kidder 20 and 40, LeBlanc 450 and 900 (both meshes) never fire
      it; Saltzman, Sedov and Guderley as above, the Lagrange-AMR decks as
      above (`NOTES.md`, "Task 39b")
- [x] Cleanup: the driver's `StepStart` removed; `MovingParts`,
      `moving_parts` and `restore` are public in `scheme.hpp`, used by the
      corrector and by the driver's retry
- **Stop condition: not met; Luca agreed (2026-12-23) and accepted the
  task:** Woodward-Colella's L1 up to 0.2% larger, the scheme more robust.
  The one gated number that moved beyond its printed digits is
  Woodward-Colella Euler-AMR's ratio, 0.395x to 0.396x (the gate allows
  0.5x): the run the limiter is for, at the value the experiment behind
  this task predicted (`NOTES.md`, "After Task 39"). Woodward-Colella's
  Euler runs need no retry. Everywhere else it
  fires the gated numbers held to their printed digits: Woodward-Colella
  Lagrange-AMR's 0.116x (its L1, not itself gated, 9.109e-3 to 9.120e-3),
  Sedov-AMR, Saltzman, Guderley, Sedov
- **Found, not done:** the retry catches a failure only inside the step
  (the predictor's state, or Newton). A second-order step whose own result
  is tangled or negative is caught by the next step's timestep
  controller, outside the retry, and the run fails. That is how every
  other failure-policy candidate failed (Sod at CFL 1.93-2.55, LeBlanc at
  CFL 1.5, LeBlanc and Noh unlimited). Checking each step's result inside
  the retry (one more `cell_thermo` per step) would close it
  (`decisions.md`, "Numerical failure policy"). Luca (2026-12-23): close
  it before Task 40, Task 39c below

## Task 39c — The retry checks the step's own result — ✅ DONE
Decided by Luca (2026-12-23): close the gap Task 39b found now, before
Task 40, so the retry is complete when MPI makes it collective. The retry
catches a failure only inside the step (the predictor's state, checked by
the corrector's `cell_thermo`, or Newton). A second-order step whose own
result has a tangled cell or a negative internal energy is caught by the
next step's timestep controller (`stable_dt`'s `cell_thermo`), outside the
retry, and the run fails: Sod at order 2 and CFL 1.93-2.55, LeBlanc at CFL
1.5, Noh and LeBlanc unlimited (`NOTES.md`, "Task 39b"). In Euler mode the
remap runs in between: it throws on a tangled cell (outside the retry
too) but checks no internal energy, so a negative one can be remapped
away unseen.

Files: `src/app/driver.{hpp,cpp}`, `tests/unit/test_driver.cpp`,
`docs/{decisions,NOTES,roadmap,backlog}.md`, `README.md` (its
failure-policy bullet); `docs/vv_catalog.md` only if a reported number
changes; `tests/reference_dumps/` only as Luca decides.
- [x] The check: the second-order step's result goes through
      `cell_thermo` inside the retry's `try`, so a `NumericalFailure` there
      redoes the step at first order, logged and counted as now (the
      first-order redo's result is already checked). The check only reads
      the state, so a run where it never fails is unchanged, bit for bit.
      Order 1 unchanged: no retry to fall back to. The step's V_p and its
      entropy-limited cell-stages go into locals, kept only once its result
      passes: a step redone adds no cell-stages, as before, and the redo
      gets the previous step's V_p (unused at first order)
- [x] `driver.hpp`'s comment on `run`; `decisions.md`, "Numerical failure
      policy" (the gap closed; what stays outside the retry: the remap, the
      regrid, and a first-order run's step); `roadmap.md`'s open entry;
      `README.md`'s bullet
- [x] Tests (ctest 194 green). `test_driver.cpp`: Sod (100 x 2 x 2) at
      order 2 and CFL 2, the first candidate tried: step 1 goes through
      (`scheme_step` returns) but its result has cell 201 tangled
      (`cell_thermo` throws `NumericalFailure`), checked directly in the
      test; the run now reaches t = 0.2 (198 steps, 1.7 s) with step 1
      redone, the log line ("step 1 from t = 0 redone at first order: cell
      201 has non-positive volume") and the count, conserving mass and
      total energy to 1e-13. Red on the Task 39b driver ("step 2 from t =
      0.0169031 failed: cell 201 ..."). All of Sod's candidate CFLs pass
      now with step 1 redone: 1.93, 2.0, 2.2, 2.4, 2.55 (192-782 steps). The
      failure-policy test (Woodward-Colella 125 unlimited at CFL 1.5) keeps
      its 2 steps redone, unchanged
- [x] Bit-identity: `benchmark.py`, both producers, **every dump
      identical** (Guderley 50's intermediate dumps included). Nothing to
      re-baseline
- [x] Re-validation: `amr_gate.py`, both modes, and `convergence.py`,
      every family at both orders: **both gates pass, and the check fires
      in no run** (no step redone in any of the 18 gate runs or the 48
      convergence runs), so every dump is the Task 39b build's, bit for
      bit: every gated and reported number equals `vv_catalog.md`'s to its
      printed digits, and the limiter's cell-stages are Task 39b's.
      Checked directly on 14 gate runs (Sod and Woodward-Colella, uniform
      and AMR, both modes): run again on the Task 39b binary, every dump
      byte-identical (`NOTES.md`, "Task 39c")
- [x] Cost: one thread, quiet machine, alternating with the Task 39b
      build, best of 3, structured mesh, order 2: **+0.9% on Sod 200, +2.7%
      on Noh 200, +1.7% on Kidder 20**, the dumps of both builds identical
      (`NOTES.md`, "Task 39c"). Not traded against the check. Handing the
      thermo to the next step's controller: not done (it needs a
      `stable_dt` taking the thermo, in `timestep`, outside this task's
      files, for 1-3% in Lagrange mode only)
- Out of scope: failures in the remap or the regrid, EOS out-of-domain
  and NaNs in general (`roadmap.md`); the retry across ranks (Task 40)
- **Stop condition:** if the check fires on a run that passed before and
  changes a gated v0.2/v0.3/v0.4 number beyond its printed digits, or no
  deck is found whose step fails on its own result and passes at first
  order after 2-3 genuine attempts, stop and report. **Not met:** the
  check fires on no run that passed before, and the first candidate (Sod
  at CFL 2) was the trigger

## Task 40 — MPI — ✅ DONE
Files: `CMakeLists.txt`, `CMakePresets.json` (the `mpi` preset),
`.gitignore` (`build-mpi/`), `src/sync/{sync.hpp,CMakeLists.txt}`,
`src/sync/sync.cpp` (new), `src/mesh/{mesh.hpp,mesh.cpp,CMakeLists.txt}`,
`src/forest/forest.{hpp,cpp}`, `src/hydro/{hydro.hpp,hydro.cpp,scheme.cpp}`,
`src/timestep/timestep.cpp`, `src/remap/remap.cpp`,
`src/amr/{amr.hpp,amr.cpp,criteria.hpp,criteria.cpp}`, `src/io/dump.{hpp,cpp}`,
`src/app/{driver.hpp,driver.cpp,main.cpp}`,
`tests/unit/{CMakeLists.txt,test_driver.cpp}`,
`tests/unit/{test_main.cpp,test_partition.cpp}` (new),
`scripts/benchmark.py` (`--ranks`),
`docs/{decisions,deck_format,SETUP,NOTES,roadmap,backlog}.md`, `README.md`. **Flagged:** `tests/unit/test_timestep.cpp` (`sync` no longer
offers a sum of doubles, which ranks would round differently; the test
sums an integer); the unit tests' main is ours now (`test_main.cpp`: MPI
for the forest in the MPI build); the order of AMR item 3 (below).
- [x] The MPI build: `ENABLE_MPI=ON` finds the system's MPI (OpenMPI 4.1.6,
      `libopenmpi-dev`, the one system package; `docs/SETUP.md`) and
      builds libsc and p4est with it; the `mpi` preset builds it in
      `build-mpi/`. The default build is unchanged and needs no MPI
- [x] `src/sync/`, the only MPI-aware code above the forest (`sync.hpp`
      has no MPI): a `Session` (MPI from main), min/max reductions of
      doubles, integer sums, any; `first_failure` and `collectively`
      (collective errors: the lowest key's message on every rank);
      `after_error` (a rank failing alone aborts the run after a minute,
      instead of a hang); halos from requests (`make_halo`), ghost syncs and
      the reverse OR; gathers and broadcasts in rank order
- [x] Each rank's mesh (`Forest::mesh`, `mesh::Partition`, paper Sec.
      4.2.2): its leaves and p4est's full ghost layer in global order, each
      ghost complete (its shape bits from its owner,
      `p8est_ghost_exchange_custom`), external faces in their global owner's
      node order (three cases), internal and external nodes, node ownership
      by the paper's rule (the lowest cell with the node as an octant
      corner), the cell halo from p4est's ghosts and mirrors, the node halo
      from requests. One rank: no partition, the mesh of Tasks 34-35
- [x] The step: `cell_thermo`'s energy scale over all ranks and its
      failure for the lowest cell over all ranks (global ids in messages);
      the Newton solve over the internal nodes with its tests over all
      ranks, the external nodes' V_p synced at its end (so a ghost's
      gradients, impedances, entropy limiting, forces and update are its
      owner's); the SP-V factors synced; the entropy limiter's count over
      all ranks; `stable_dt` over the rank's cells
- [x] The remap: the wall planes summed in global face order (gathered),
      ghost gradients and FCR coefficients synced, external faces skipped,
      the ALE CFL, violations and counts over all ranks, the ghosts' state
      synced after each substep
- [x] AMR: the criterion's refine requests synced per buffer layer; the
      regrid (`amr::regrid`) as one rank's: fates and item 3's sides
      synced, Alg. 2 and item 3 level by level with each level's positions
      synced, refused families reported to their ranks, the held rings
      spread one neighborhood per round, every decision and count over all
      ranks; `amr::repartition` after each regrid that changes the mesh
      (`Forest::partition`, families kept, state and node positions and
      velocities carried by `p8est_transfer_custom`); the initial
      refinement and adaptation repartitioned too
- [x] The driver and I/O: rank 0 writes the log, errors and dumps (every
      rank's cells and owned nodes gathered in global order); the initial
      state on the rank's cells, then synced (its errors collective); the
      energy spike's mass and the AMR totals summed in global order; global
      cell counts in the log; the structured mesh and probes refused on
      several ranks
- [x] **Changed, flagged:** AMR item 3 moves its nodes level by level from
      the coarsest instead of in cell order (`decisions.md`, "AMR"): ranks
      need it, and it is the order where every moved node ends at the
      midpoint of its final edge. The orders differ only where a coarser
      cell's move reaches a finer cell numbered first: no run checked here
      has one (every AMR dump equals the Task 39c binary's, below)
- [x] Tests. `test_partition.cpp` ("[mpi]", in ctest on 1 rank and under
      `mpiexec` on 2, 3 and 4): the sync layer; each rank's cells and
      ghosts against the whole mesh (built on each rank alone,
      `Forest::Ranks::ThisRank`), node lists, faces in order, owners and
      every nodal face vector bit for bit, positions, node ownership and
      numbering, both halos, on 7 forests (uniform, refined around a point
      and in a band, a slab, a corner, two random three-level forests, 3
      cells for 4 ranks), each repartitioned and as refined; all three
      kinds of external face reached at 2, 3 and 4 ranks; repartition
      carrying data, families kept; `amr::regrid` then `amr::repartition`
      against the whole forest's regrid, stats and every bit of state, on
      60 random forests (distortions, flags coarsening whole families,
      second-order remap, node velocities: 57 regrids, 24 of them held, 3
      failing alike) and on bent families whose coarsening is refused (18
      refusals over 12 cases; another rank's cell reporting the family 6,
      10 and 12 times on 2, 3 and 4 ranks, counted once by hand). `test_driver.cpp` ("[ranks]", MPI build
      only): every forest deck of `decks/` (34, cut to ~30 steps, the AMR
      ones regridding every 5) on 1, 2 and 4 ranks, dumps and logs
      identical; the first-order retry (inside the step and in its result),
      the entropy limiter, 2 ranks of 2 threads, 3 cells on 4 ranks with
      AMR, a failing run's message, the refusals. ctest: 200 green in
      `build/`, 205 in `build-mpi/` (the same 200 on one rank, the two
      "[ranks]" tests, 152 s and 42 s, and "[mpi]" on 2, 3 and 4 ranks)
- [x] Bit-identity (`NOTES.md`, "Task 40"). `benchmark.py`, one repeat:
      structured 8 of 8 and forest 7 of 7 identical to their references
      (`build/`), forest 7 of 7 from the build without OpenMP and on 2 and
      4 ranks (`--ranks`). The AMR gate decks to t_end on 2 and 4 ranks
      against the Task 39c binary on one: Sod-AMR and Woodward-Colella-AMR
      in both modes, Sedov-AMR in Lagrange mode (485 regrids, up to 23853
      cells), and in Euler mode to t = 0.1; every dump and summary line
      identical
- [x] Speed, quiet machine, best of 2, one thread per rank (`NOTES.md`):
      2 ranks run the forest benchmark's Sod 200, Sedov 60 and Taylor-Green
      80 1.78x, 1.67x and 1.61x faster than the Task 39c binary, a little
      faster than 2 threads (1.54x, 1.64x, 1.55x); one rank costs MPI's
      start-up (~0.3 s) and under 1% more. Not a gate item
- Out of scope: load balance by cost, overlap of communication and
  computation, a faster `find_walls` (`decisions.md`, "MPI ranks keep one
  rank's arithmetic", "Not done")
- **Stop condition** (`decisions.md`, "Ordering", rule 3): if an operation
  could not keep one rank's bits, stop and report; the rule is not
  loosened. **Not met:** every operation keeps them

## Task 40b — The thin slab on the AMR runs (gate item 6) — fix in; stop condition reached (decided by Luca: Sedov to Task 40c, then reported; Woodward-Colella reported in both modes, the FCR's fix Task 42)
Decided by Luca (2026-12-24): solve item 6 of the v0.4 gate as its own
task, before the acceptance task, as Tasks 39b and 39c were split off
before Task 40.

**The problem.** Item 6 ("Thin slab on the forest"): in the AMR runs of
items 2-4, v_z stays at round-off and the z layers of every refined column
are equal to round-off. It does not hold (`vv_catalog.md`, both AMR
sections): |v_z| up to 3.0e-5 on Woodward-Colella, 1.5e-5 on Sedov, 8.7e-9
on Sod (1.0e-4 with Adiff) in Lagrange mode; in Euler mode the z layers of
a column differ by up to 3.3e-5 in density on Sod, 2.5e-4 on
Woodward-Colella and 3.0e-4 on Sedov, |v_z| up to 3.7e-5. Without AMR the
same flows stay symmetric to round-off: uniform Sod 200 x 4 x 4 in Euler
mode (columns to 2e-13, |v_z| 2e-15, since the ghost images at walls of
Task 36), the uneven forest (1e-14, columns 6e-14), Task 37's static-AMR
Sod and ctest's half-size Sod-AMR (1e-12), uniform Sedov (v_z below
4e-16).

**The bound: what "round-off" means in item 6** (decided by Luca,
2026-12-24, before any run; not changed after seeing results, as the
gate's other bounds). On every AMR run of items 2-4, in both modes, in
the final dump:
- **|v_z| <= 1e-11 x max |V|**, the largest |v_z| of any cell against the
  largest speed |V| of any cell of the same dump;
- **(max rho - min rho) / min rho <= 1e-11** over the z layers of every
  x-y column (the cells of one column, `amr_gate.py`'s `thin_slab`).
Ten times the 1e-12 that the static-AMR and half-size Sod-AMR runs reach,
since the gate runs take up to 5233 steps. The 1D runs (Sod,
Woodward-Colella) report |v_y| the same way, not gated.

**Found** (`NOTES.md`, "Task 40b"). The layers part in the regrid, not in
the hydro step. A regrid adds no transverse velocity, as Tasks 38-39 saw,
but its AMR remap parts each column's cells (mirror-symmetrically), and the
next step turns that into transverse velocity. The cause is no discrete
switch: the remap's least-squares fit on the fine side of a level change
reads a 1D profile's curvature as a gradient across the slab, and a refined
cell's children take it.

Files: `src/mesh/mesh.hpp` (`Mesh::cell_level`), `src/forest/forest.cpp`,
`src/remap/{remap.hpp,remap.cpp}`,
`tests/unit/{test_remap,test_driver,test_partition}.cpp`,
`scripts/amr_gate.py` (item 6 gated),
`docs/{decisions,NOTES,vv_catalog,roadmap,backlog}.md`, `README.md`.
**Flagged:** the cause is in the remap, not in `src/hydro/` or
`src/amr/amr.cpp` as expected, hence `src/remap/`, the levels it reads
(`mesh.hpp`, `forest.cpp`) and `test_remap.cpp`; `test_partition.cpp`, one
line: each rank's levels, ghosts included, are the whole mesh's.
- [x] Reproduced small: ctest's half-size Sod Euler-AMR (2 s). The regrid
      at step 10 parts its columns by 1.3e-4 in density with the
      transverse velocity at 3e-16; step 11 makes 5.7e-6 of it
- [x] Traced: the level-1 parents at x = 0.55 got a density gradient 4%
      across the slab from a fit through the level-0 cell next to them
      (its centroid, and its wall images, off their axes); their children
      took it. Every switch of the step takes one branch per column at
      the step after the regrid, SP-V's near-rest test included
- [x] Fixed at the root (`decisions.md`, "Remap"): the fit leaves out the
      cells of a lower level, with their images; the limiters' controls
      and the bounds keep them; uniform meshes unchanged bit for bit
- [x] Item 6 gated in `amr_gate.py` (`SLAB_BOUND`, 1e-11 on both
      quantities, on the six runs of items 1-4; |v_y| and the other AMR
      runs reported)
- [x] Tests: `test_remap.cpp`, a field curved along a slab of levels 0, 1
      and 2 side by side (1D and 2D): red before, green after;
      `test_driver.cpp`, the ctest case on the small deck in both modes
      (the half-size Sod-AMR with Adiff: red before, 5.2e-6 and 2.4e-5;
      green after, 3.4e-15 and 1.5e-13), and the half-size Euler-AMR
      test's 1D check at the bound instead of 1e-3
- [x] ctest 202 green in `build/`; in `build-mpi/` "[ranks]" (every forest
      deck, AMR included, on 1, 2 and 4 ranks) and "[mpi]" (2, 3, 4 ranks)
      green; `benchmark.py`, both producers: every reference dump
      identical. `convergence.py`'s runs use neither the remap nor AMR:
      unchanged by construction
- [x] `amr_gate.py`, both modes, on the final binary: items 1-4 pass, no
      step redone. **Item 6 holds on Sod-AMR in both modes and fails on
      Woodward-Colella-AMR and Sedov-AMR in both** (|v_z|, z layers):
      Lagrange 3.1e-14, 1.7e-11 and 3.9e-5, 1.8e-6; Euler 3.5e-8, 8.2e-6
      and 1.2e-7, 3.2e-5 (`vv_catalog.md`). Printed numbers moved on the
      runs whose layers parted: Sod Euler-AMR 1.101x to 1.091x,
      Woodward-Colella-AMR 0.116x to 0.110x (L1 9.120e-3 to 8.598e-3),
      Woodward-Colella Euler-AMR 0.396x to 0.395x, cell counts; every bound
      met, the uniform runs bit-identical (`NOTES.md`, "Task 40b")
- **Stop condition** (if 2-3 genuine attempts do not find the branch, or
  the only fixes found change a reference dump, or move a gated
  v0.2/v0.3/v0.4 number beyond its printed digits, stop and report what was
  traced and where the mirror cells part): **reached; Luca to decide.**
  None of the four runs fails through AMR any more: each cause is traced
  (`NOTES.md`, "Task 40b") and shows without AMR, and the only fixes found
  change other runs, reference dumps among them. The stencil fix is in as
  found, the AMR part of item 6; the gated v0.4 numbers it moves are those
  of the runs whose layers it stops parting (as Task 39b's ratio, by our
  reading not a stop by itself; **confirmed by Luca, 2026-12-24**, with
  Task 40c's go/no-go as written).
  1. *Sedov, both modes: SP-V's velocity factor at a speed maximum* (a
     uniform 60 x 60 x 4 slab does it; first order and unlimited second
     order do not). A fix changes SP-V (paper Eq. 7), so every
     second-order run, the benchmark's reference dumps among them.
     Options: (a) a task to remove the factor's sensitivity to round-off
     where it binds on a small projected jump (an experiment counting a
     range within 1e-12 as none keeps the slab at 1e-14, but is a
     threshold), with the reference hashes rewritten on Luca's decision;
     (b) item 6 on Sedov reported, not gated. **Decided by Luca
     (2026-12-24): (a), as Task 40c** (below), before the acceptance.
     Task 40c reached its stop condition, so **(b)** (Luca, 2026-12-27;
     `amr_gate.py`).
  2. *Woodward-Colella, Euler mode: the remap's FCR* (a uniform 250 x 2 x 2
     Euler run does it). A fix changes our FCR coefficients (Eqs. 15-18),
     so every Euler run, the gate's uniform comparators included. Options:
     (a) a task to make the coefficients robust (three sensitivities named
     in `NOTES.md`); (b) item 6 on Woodward-Colella Euler-AMR reported,
     not gated. **Decided by Luca (2026-12-27): (b) for the acceptance,
     and (a) as Task 42, after it** (`amr_gate.py`'s `GATED_SLAB`; on Task
     40b's kept gate dumps the gate then fails on decision 3 only).
  3. *Woodward-Colella, Lagrange mode: 1.7e-11 at the spike.* The uniform
     500 x 4 x 4 reference ends at 1.0e-11 by itself, over 7325 steps (the
     bound was sized for Sedov's 5233). Options: (a) a bound relative to
     the uniform reference's own spread; (b) 1e-11 kept, failing until
     something lowers it (SP-V's experiment gives 1.0e-11). **Decided by
     Luca (2026-12-27): neither; reported, not gated, as decisions 1 and
     2**, the uniform reference's spread reported beside it (`amr_gate.py`).
     (a) passes only with a factor of 1.7 or more, chosen after seeing
     the result; the check that matters for AMR stays gated on Sod-AMR in
     both modes. On Task 40b's kept gate dumps the gate then passes, items
     1-4 and 6 in both modes.

## Task 40c — SP-V's velocity factor at a speed maximum (item 6 on Sedov) — stop condition reached (Eq. 7 stays; item 6 on Sedov reported, not gated)
Decided by Luca (2026-12-24): option (a) of Task 40b's first decision, as
its own task before the acceptance, as Tasks 39b, 39c and 40b were split
off before theirs.

**The problem.** SP-V's velocity factor (paper Eq. 7) amplifies the z
layers' round-off on Sedov, AMR or not, so item 6 fails on Sedov-AMR in
both modes (Task 40b): |v_z| 3.9e-5 of max |V| and the z layers 1.8e-6
apart in Lagrange mode; 1.2e-7 and 3.2e-5 in Euler mode, where the remap's
FCR may add its share (Task 40b, decision 2). A uniform 60 x 60 x 4 slab
without AMR (cubic cells, the finest of a half-size Sedov-AMR) does the
same, in bursts: 5e-14 to 3e-11 over steps 35-37, 4e-9 to 6e-8 at steps
53-54, 2.5e-6 by step 76, each time the shock enters a new ring of cells
near the axis. At first order, and at second order without limiter, it
stays at 1e-14 over the same 120 steps.

**What is known** (`NOTES.md`, "Task 40b"):
- the cell: the diagonal cell next to the axis (r = 0.07), the fastest of
  its stencil; its four layers took chi_V = 0, 1.7e-12, 3.8e-12 and 0 at
  step 35, and 0, 2.4e-10, 1.2e-9 and 0 at step 36;
- the mechanism: Barth-Jespersen gives it (hi - ref) / (projected jump),
  hi being the fastest of its own column, so the factor is the layers'
  round-off over the jump; and Eq. 7 scales the whole velocity gradient
  by it, its part across u = V_c / |V_c| included, which the projected
  controls do not bound. Each stage hands the column's round-off back
  multiplied by |G h| over the projected jump;
- a threshold is no fix: counting a range within 1e-12 of the reference
  as none keeps the uniform slab at 1.3e-14, but chi_V still moves by
  d(hi) / jump wherever it binds on a small projected jump. The same move
  on the FCR (a margin within the band counted as the band) made
  Woodward-Colella Euler-AMR worse, 8.2e-6 to 4.6e-4;
- at any cell that is the fastest of its stencil the factor is 0 or
  round-off over the jump, which drops nearly the whole velocity gradient
  there, its part across u included: an accuracy question as well as a
  symmetry one;
- the factor is part of Woodward-Colella Lagrange-AMR's 1.7e-11 at its
  spike too (item 6's bound is 1e-11): the threshold experiment took it
  to 1.0e-11.

**The candidate** (to try first; another may replace it if it meets the
same terms): one factor per part of the velocity gradient, each scaling
only what its own controls bound.
- The part along u, u u^T (grad V), by chi_V as now (Eq. 7, with its
  near-rest direction and its pressure-boundary controls).
- The part across u, (I - u u^T)(grad V), by its own factor: the largest
  in [0, 1] keeping |(I - u u^T)(grad V)(x_p - x_c)| at c's nodes within
  the largest |V_c' - (V_c' . u) u| over C(P(c)), the neighbours'
  velocity across u.
A limited corner value then moves by round-off when its inputs do
(Barth-Jespersen's own bound), with no threshold and no new parameter,
and stays rotation-invariant as SP-V is. A 1D flow keeps SP-V's limited
gradient to round-off (its part across u is round-off). The entropy
limiter (Task 39b) sets both factors to 0 where it sets chi_V to 0 now.
Open, for the task: the controls of the part across u at Pressure
boundaries (Tasks 23b, 23d). It departs from the paper, whose Eq. 7
scales the whole gradient by one factor: "our choice" in `decisions.md`,
with the reason.

**Plan.**
- The split as a third `scheme.limiter` value, so that `"sp-v"` stays the
  default and every reference dump stays as it is while the split is
  measured (`decisions.md`, "Ordering", rule 4: the reference hashes are
  never rewritten).
- The uniform 60 x 60 x 4 slab first (minutes): item 6's two quantities at
  step 120, and the factors of the diagonal cell's four layers (equal to
  round-off across them).
- Then the gated numbers with the split in place of SP-V: `convergence.py`
  (v0.2, v0.3) and `amr_gate.py` (v0.4, both modes), against the terms
  below.
- If they are met, adoption is Luca's decision, on those numbers: whether
  the split becomes the default, and how the reference decks then keep
  their hashes (by naming `"sp-v"`, for instance).

**Go/no-go** (fixed now, before any run; not changed after seeing
results):
- the uniform 60 x 60 x 4 slab within item 6's bounds at step 120
  (|v_z| <= 1e-11 x max |V|, the z layers of every column within 1e-11 in
  density, relative);
- every gated v0.2/v0.3/v0.4 number within its printed digits or better
  (a smaller error), every bound met, items 1-4 of the v0.4 gate passing
  in both modes with no step redone;
- no threshold and no new parameter.
Reported, and traced if still above the bound: item 6 on Sedov-AMR in
both modes (Euler mode may keep the FCR's share) and on Woodward-Colella
Lagrange-AMR.

Files (expected; any other is flagged):
`src/hydro/{limiter,gradients,scheme}.{hpp,cpp}` (the factors, and the
reconstruction that applies them), `src/io/deck.cpp` and
`docs/deck_format.md` (the limiter's name),
`tests/unit/{test_limiter,test_driver}.cpp`,
`docs/{decisions,NOTES,vv_catalog,roadmap,backlog}.md`; `README.md` if a
reported number changes.

Tests:
- `test_limiter.cpp`: a cell that is the fastest of its stencil, its
  column mates' velocities off by round-off: the split's limited corner
  velocities differ by round-off only (red with `"sp-v"`); a 1D velocity
  field: the split's limited gradient is SP-V's to round-off; the SP-V
  cases unchanged;
- `test_driver.cpp`: the smallest uniform Sedov slab that is red today,
  green with the split (item 6's bounds), in Lagrange mode;
- ctest green in `build/` and `build-mpi/` (the ranks' bit-identity);
  `benchmark.py`, both producers: every reference dump unchanged;
- the re-validation with the split in place of SP-V: `convergence.py` and
  `amr_gate.py` (~3.3 h), every printed number held or the change
  explained.

Files: as expected; none flagged.
- [x] The split, a third `scheme.limiter` value, `"sp-v-split"`
      (`decisions.md`, "Limiter: SP-V split"): `split_velocity_limiters`,
      the reconstruction applying both factors, the ghosts' factors and
      u synced; at Pressure boundaries the part across u has the same
      node velocities as controls as the part along u (the open point)
- [x] The uniform 60 x 60 x 4 slab within item 6's bounds: 1.0e-14 and
      8.5e-16 at worst over the 120 steps (SP-V: 2.5e-6, 2.3e-7); the
      diagonal cell's factor across u exactly 1 in its four layers, along
      u 0 or 3.8e-15 (`NOTES.md`, "Task 40c")
- [x] Tests: `test_limiter.cpp`, the speed maximum (SP-V's limited corners
      267 round-offs apart across the layers, the split's 2), a 1D field
      (SP-V's corners exactly, and to round-off with noise), the part
      across u and its Pressure-boundary controls; `test_driver.cpp`, the
      10 x 10 x 2 Sedov slab (red with SP-V, 2.7e-6 and 2.0e-7; green with
      the split, 5.6e-15 and 2.3e-16), and the split on Sedov-AMR and
      Kidder 10 on 1, 2 and 4 ranks
- [x] ctest 207 green in `build/`, 5 of 5 in `build-mpi/` (the split's
      ghost sync shown needed: without it the ranks section fails);
      `benchmark.py`, both producers: every reference dump identical
- [x] Re-validation with the split in place of SP-V: the other checks of
      both scripts pass, items 1-4 in both modes with no step redone, but
      **gated numbers are worse beyond their printed digits**: Saltzman
      (all three), Sedov 120 (1.896e-2 to 2.361e-2), Guderley at 0.6 (all
      three) and 0.9 at 100, Kidder 10 and 20 (one in the last digit),
      Sedov-AMR 0.973x to 1.196x (bound 1.2x) (`vv_catalog.md`, "SP-V's
      split")
- [x] The change explained (`NOTES.md`, "Task 40c"): the room across u is
      a disk, bounding the part's length, not its direction; where u is
      not the flow's direction (near rest, or just set moving, at a shock
      running into gas at rest) the part across u goes nearly unlimited
      where chi_V cut it. The entropy limiter fires far more (Saltzman 50:
      632 cell-stages, none with SP-V), and the gas ahead of Sedov's
      shock moves
- [x] Item 6 reported: Woodward-Colella-AMR within the bound with the
      split (2.0e-14, 5.7e-12); Sedov-AMR 4.3e-5, 1.5e-10, traced in
      Lagrange mode to an odd-even mode in z of the split's own, at
      near-rest cells ahead of the shock (none with SP-V); Sedov Euler-AMR
      1.5e-8, 9.1e-6, not traced (its spread in the hot core, the FCR's
      place in Task 40b)

**Stop condition:** if 2-3 genuine attempts (the candidate, or another
that meets its terms) do not keep the uniform slab within 1e-11, or the
split moves a gated v0.2/v0.3/v0.4 number for the worse beyond its
printed digits, stop and report: Eq. 7 stays, and item 6 on Sedov is
reported, not gated (Task 40b, decision 1(b)). **Reached** (2026-12-26),
on the gated numbers: the slab holds, but the split moves Saltzman, Sedov
120, Guderley, Kidder and Sedov-AMR for the worse. Eq. 7 stays; the split
stays a non-default limiter value, as measured. Left for Luca:
- `amr_gate.py` still gated item 6 on Sedov-AMR in both modes: reporting
  it instead is a one-line change, not made here (the script is not among
  the task's files). **Decided by Luca (2026-12-27): reported**
  (`amr_gate.py`'s `GATED_SLAB`; on Task 40b's kept gate dumps the four
  Sedov runs' item 6 shows as reported, and the gate fails on
  Woodward-Colella's item 6 only, decisions 2 and 3 of Task 40b);
- the split itself: kept as measured (as the MM limiter was kept in Task
  23c until Task 24b removed it), or removed. A bound that keeps the
  direction of the part across u (along each corner's own direction,
  within the controls' range) would restore Barth-Jespersen's property
  there; untried, whether it holds the slab and the gated numbers is not
  known. **Decided by Luca (2026-12-27): kept until Task 43**, a limiter
  task after the v0.4 acceptance that starts from it and ends by adopting
  a limiter or removing the split.

Not in this task: the remap's FCR and Woodward-Colella Lagrange's bound
(Task 40b, decisions 2 and 3), still Luca's.

## Task 41 — v0.4 acceptance — ✅ DONE (gate met)
Files: `scripts/make_report.py`, `scripts/plot_amr.py` (new),
`docs/figures/` (`profiles_sod_amr.png`, `profiles_woodward_colella_amr.png`,
`sedov_amr.png` new; seven redrawn),
`docs/{roadmap,vv_catalog,NOTES,backlog}.md`, `README.md`. Also changed,
flagged: `scripts/amr_gate.py`, its `main` split into `selected`,
`run_all` and `checks` so `make_report.py` runs the gate's runs in its own
pool and prints its checks; its output on Task 40b's kept dumps is the
same bytes before and after. No source change: the final build is Task
40c's source. Numbers in `NOTES.md`, "Task 41".
- [x] The gate on the final build, items 1-4 and 6, both modes
      (`amr_gate.py`): **PASS**. Its 18 dumps have the SHA-256 of Task
      40b's kept gate dumps, its output is theirs but for the runtimes, and
      no step is redone at first order. The thin slab (item 6) gated on
      Sod-AMR in both modes, where it holds (at most 4.1e-14 and 7.7e-13);
      on Sedov and Woodward-Colella reported (Luca's decisions in Tasks
      40b and 40c), as are the 500 x 4 x 4 reference's own 1.0e-11
- [x] Item 5, the switch to the forest: ctest's "producers" tests pass;
      `make_report.py --expensive --fresh` gives `vv_catalog.md`'s tables,
      every number (66), gates PASS, its 86 convergence dumps bit-identical
      to Task 39c's; the hand-rolled mesh still gives Task 26's hashes
      (`benchmark.py`, 8 of 8)
- [x] Item 7, threads and ranks: every dump bit-identical at 1, 2 and 4
      threads, from `build-serial/` and on 1, 2 and 4 ranks. The
      benchmark's 7 forest decks against their hashes (`benchmark.py`);
      the AMR gate's runs against its one-thread dumps, dump and log lines
      (AMR summary, entropy limiter, redone steps): the 14 Sod and
      Woodward-Colella runs in full, Sedov-AMR in both modes cut to t =
      0.1 (Luca, 2026-12-28: identity checks run short), 16 of 16 in each
      configuration. Sedov-AMR in full at 4 threads: identical, in 26.0
      min against the uniform 120's 19.5 (1.33x, one run, no other job)
- [x] The report: `make_report.py --expensive` runs the AMR gate's runs in
      its pool too (OUT/dumps/amr) and writes the Lagrange-AMR, Euler-AMR
      and thin-slab tables, every check of the gate, and three figures
      (`plot_amr.py`): Sod-AMR and Woodward-Colella-AMR (density and each
      column's level, both modes, against the uniform runs; paper Figs.
      21-22, 25-26) and Sedov-AMR (final meshes, density against radius,
      cells over time; Figs. 28-29), in `vv_catalog.md`, "v0.4
      acceptance". `--expensive` now costs ~3 h on 2 cores, ~10.5 h of
      CPU, the three Sedov-AMR runs started first
- [x] ctest: 207 of 207 in `build/` and in `build-serial/`, 212 of 212 in
      `build-mpi/`

## Task 42 — Robust FCR coefficients — ✅ DONE (go/no-go met; item 6 gated on Woodward-Colella Euler-AMR)
Decided by Luca (2026-12-27): after the v0.4 acceptance, the fix of Task
40b's second decision, (a). Its go/no-go, stop condition and first
candidate agreed by Luca (2026-12-28), as proposed, before any gate run.

**The problem.** Our FCR coefficients (paper Eqs. 15-18, `decisions.md`,
"FCR") amplify round-off between a slab's z layers in Euler mode, AMR or
not: Woodward-Colella Euler-AMR ends 8.2e-6 apart, and a uniform 250 x 2 x
2 Euler run without AMR peaks at 3.6e-5 (1.7e-7 at the end; `NOTES.md`,
"Task 40b").

**Found before the plan** (`NOTES.md`, "Task 42"; the uniform 250 x 2 x 2
slab only, in a scratch build). Eq. 18 bounds the corrected internal
energy E_corr = E + H, H = K - |P|^2 / 2m the kinetic energy the momentum
projection loses (Eq. 17). Its margin carries the internal energy's
round-off (of order eps e), but H moves on the kinetic scale (v . dP): in
hot gas near rest the coefficient moves by e / K times the round-off, and
the hydro step feeds it back with a gain of about 1 / Mach. That is the
wall cell of Task 40b (the upper bound, a near-rest maximum of rho eps,
heated by H). Both sides of Eq. 18 do it: every face the baseline limits
on the slab is limited through H; bounding only E above (Eq. 16's form)
leaves one-step jumps (2.9e-10) through Eq. 18's lower bound.

**The candidate** (agreed first): two coefficients per face, each limiting
only what its bound can resolve.
- Mass, momentum and kinetic energy: the density bounds as now, and Eq.
  18's lower bound with the internal energy at first order (a fallback: it
  binds only where H alone breaks the bound).
- The internal energy E: Zalesak in/out on its own corrections; E at or
  below its stencil's maximum (Eq. 16's form, which first order always
  meets: no "unbounded" cells), and E_corr = E + H at or above its
  stencil's minimum given the first coefficient's H (Eq. 18's lower bound).
- Each bound then holds for any mixed face coefficients; the loop that
  zeroes a cell stays only as the fallback's safety net. The conversion's
  heating stays unbounded above, as at first order.
The alternative, without the fallback, is robust by construction but gives
up Eq. 18's lower bound where H alone breaks it (1.4e-3 below the stencil's
minimum on the slab).

**Go/no-go** (agreed by Luca, 2026-12-28, before any gate run; not changed
after seeing results):
- the uniform 250 x 2 x 2 Woodward-Colella Euler slab within item 6's
  bounds at every step (|v_z| <= 1e-11 x max |V|, the z layers of every
  column within 1e-11 in density, relative). Seen before the terms were
  set, on the scratch build: 4.1e-12 at worst;
- each gated v0.4 L1 within its printed digits or smaller: Sod-AMR,
  Woodward-Colella-AMR and Sedov-AMR in Lagrange mode (their regrids'
  preprocessing remaps go through the FCR), Sod and Woodward-Colella
  Euler-AMR, and the uniform Euler comparators (Sod 200 x 4 x 4,
  Woodward-Colella 125). A ratio whose comparator moved too (Euler mode)
  holds its bound and is reported with both L1s. Items 1-4 pass in both
  modes with no step redone; cell counts, conservation and the shock
  radius within their bounds;
- every reference dump unchanged (`benchmark.py`, both producers; no
  reference deck remaps), ctest green in `build/` and `build-mpi/`, ranks
  and threads bit-identical;
- no threshold and no new parameter.
Reported: item 6 on Woodward-Colella Euler-AMR (gated again if it holds)
and on the other Euler-AMR runs; Sedov Euler-AMR's L1;
`decks/sod_euler.json`'s numbers; how often the fallback binds and whether
the safety loop fires. Unchanged by construction: v0.2/v0.3 numbers
(`convergence.py`'s runs use no remap) and the uniform Lagrangian runs.

**Stop condition:** if 2-3 genuine attempts (the candidate, or another that
meets its terms) do not keep the slab within the bound at every step, or
move a gated v0.4 number for the worse beyond its printed digits, stop and
report: the FCR stays, and item 6 on Woodward-Colella Euler-AMR stays
reported.

Files (expected; any other is flagged): `src/remap/{remap.hpp,remap.cpp}`
(the coefficients, `RemapStats`), `src/app/driver.cpp` and
`docs/deck_format.md` (the summary line's FCR counts),
`tests/unit/{test_remap,test_driver}.cpp`, `scripts/amr_gate.py`
(`GATED_SLAB`, if item 6 holds on Woodward-Colella Euler-AMR),
`docs/{decisions,NOTES,vv_catalog,roadmap,backlog}.md`, `README.md` if a
reported number changes.

**Done** (2026-12-28; numbers in `NOTES.md`, "Task 42"). The first
candidate, as agreed: no second attempt was needed.
Files: as expected. Also changed, flagged: `src/app/driver.hpp` (the
`RunResult` counters the summary line prints) and four figures redrawn
from the gate's new dumps (`docs/figures/profiles_sod_amr.png`,
`profiles_woodward_colella_amr.png`, `sedov_amr.png`, and
`profiles_sod_euler.png` from its own run); their captions hold but for
Woodward-Colella's ratio to Lagrange-AMR (11.6x to 11.3x).
- [x] Two coefficients per face in `remap_once` (`decisions.md`, "FCR"):
      theta (mass, momentum, kinetic energy) from the density's Zalesak
      bounds and Eq. 18's lower bound with E at first order; phi (E) from
      E's upper bound and E + H's lower bound given theta's H. The zeroing
      loop only as the fallback's safety net. `RemapStats` and the summary
      line count the faces limited, the cells the fallback limited and the
      cells zeroed (`deck_format.md`).
- [x] The uniform 250 x 2 x 2 Woodward-Colella Euler slab within item 6's
      bounds at every step: 4.1e-12 at worst, 3.9e-13 at the end, |v_z| at
      most 5.8e-15 of max |V| (baseline 3.6e-5, 1.7e-7). The source
      reproduces the scratch variant's dump bit for bit.
- [x] Tests: `test_remap.cpp`, the wall cell's case (columns 1.8e-8 apart
      in v_x with the old FCR, 1.5e-16 with the new), a cold state (K > E)
      in the conservation test, whose bounds now reach as far as the
      move's substeps; `test_driver.cpp`, the uniform Woodward-Colella slab
      on 125 x 2 x 2 in Euler mode within item 6's bounds to t = 0.01 (red
      before: 4.0e-9, 4.5e-7). Three tests pinned the 125 x 1 x 1 Euler
      run's entropy-limited cell-stages at 12, now 11 (steps 405-410).
- [x] The gate (`amr_gate.py`, both modes): **PASS**, the go/no-go met.
      Lagrange L1s the same to the printed digits (Sod-AMR 3.6506e-3,
      Woodward-Colella-AMR 8.5978e-3, Sedov-AMR 1.8454e-2); Euler lower,
      comparators too: Sod Euler-AMR 4.0470e-3 to 4.0383e-3 against the
      uniform Euler run's 3.7103e-3 to 3.7021e-3 (1.091x both),
      Woodward-Colella Euler-AMR 9.9380e-2 to 9.7110e-2 against the
      uniform 125 Euler run's 2.5172e-1 to 2.4400e-1 (0.395x to 0.398x,
      bound 1x). Items 1-4 pass in both modes, no step redone, cell counts
      and conservation within bounds, shock radius 0.9992.
- [x] Item 6 on Woodward-Colella Euler-AMR: 4.2e-14, 2.4e-12 (Adiff
      5.1e-14, 2.3e-12): **gated again** (`GATED_SLAB`). Reported: Sedov
      Euler-AMR 2.7e-9, 1.8e-12 (1.2e-7, 3.2e-5; |v_z| SP-V's, Sedov stays
      reported), Woodward-Colella-AMR in Lagrange mode 8.5e-12 (Adiff
      1.1e-11, just over; reported per Task 40b's decision 3). Sedov
      Euler-AMR's L1 1.0864e-1 to 1.0872e-1, its symmetry 3.46e-6 to
      2.43e-12. `decks/sod_euler.json`: 3.710e-3 to 3.702e-3, columns 2e-14
      apart. The fallback limits 16-1095 cells per Euler run; the safety
      loop zeroes none in any run.
- [x] Every reference dump unchanged (`benchmark.py --repeat 1 --threads
      1`: structured 8 of 8, forest 7 of 7).
- [x] ctest: 209 of 209 in `build/` and in `build-serial/`, 214 of 214 in
      `build-mpi/`, on the final source.
- [x] Threads and ranks bit-identical: the gate's 12 Sod and
      Woodward-Colella runs that remap in full, Sedov-AMR in both modes to
      t = 0.1 (Luca's short runs); dump SHA-256 and summary lines at 2 and
      4 threads, from `build-serial/` and on 1, 2 and 4 ranks against
      `build/` at one thread: 14 of 14 in each, and the full runs equal to
      the gate's dumps. The cut Sedov Euler-AMR run reaches all 16 of its
      full run's fallback cells. Not checked across configurations:
      Sedov-AMR after t = 0.1, its Adiff run, the 500 x 4 x 4 reference
      and the uniform Lagrangian runs (no remap in those last two).

## Task 43 — The velocity gradient's part across V_c at a speed maximum — stop condition reached (the split removed; Eq. 7 stays)
Decided by Luca (2026-12-27): a limiter task after the v0.4 acceptance,
starting from Task 40c's split (`"sp-v-split"`, kept for it) and ending by
adopting a limiter or removing the split. Its go/no-go and stop condition
agreed by Luca (2026-12-28), after the screen and before the
re-validation.

**The problem.** SP-V (paper Eq. 7) scales the whole velocity gradient by
one factor, bounded only along u = V_c / |V_c|. At a cell that is the
fastest of its stencil that factor is about 0, so the hoop strain of a
radial flow is dropped there too, and the factor amplifies round-off
across a slab's layers (item 6 on Sedov, reported since Task 40c). Task
40c's split bounded the part across u by a disk, blind to direction, and
made gated numbers worse.

**The screen** (`NOTES.md`, "Task 43"; each candidate as `"sp-v-split"` in
a scratch build: Saltzman 50 with its entropy-limiter count, Sedov 30,
Guderley 50, Kidder 10 and 20, the uniform 60 x 60 x 4 slab and ctest's
10 x 10 x 2). Five candidates, each fixing what the previous one showed:
1. each corner's part across u along its own direction e, within the
   controls' max (V' - V_c) . e, the cell's factor the least over its
   corners: the slabs part (round-off over round-off where the hoop
   strain is zero);
2. one factor per corner: the slabs hold, but the entropy limiter fires
   in 1195 cell-stages on Saltzman 50 (near-rest cells ahead of the shock,
   u a fallback), Guderley 50 50% worse;
3. Eq. 7 at near-rest cells: Kidder fails its entropy bound (0.18 at 20),
   the hoop strain cut at its sector walls, where no control lies beyond;
4. the cell's own mirror image across each Symmetry face among the
   controls: Kidder as SP-V, but Guderley's rays part (3e-5);
5. the mirror images of every cell of C(P(c)) with a node on the face:
   Guderley's rays 1.7e-16 apart, the slabs at round-off, Saltzman 50
   22% and Sedov 30 47% below SP-V; Guderley at 0.6 3.6% above at 50,
   1.2% at 100 (traced to the shock cell keeping its hoop strain; no
   defect found).

**Go/no-go** (agreed by Luca, 2026-12-28, for candidate 5, with
Guderley's loss in view; not changed after seeing results), a bounded
trade:
- every gate bound met: the v0.2/v0.3 gates (`convergence.py`), v0.4's
  items 1-4 in both modes (`amr_gate.py`), no step redone;
- the uniform 60 x 60 x 4 slab within item 6's bounds at every step;
- no threshold and no new parameter; every reference dump unchanged;
- no gated L1 more than 5% above SP-V's.
If met, Luca decides adoption on the full table; item 6 on Sedov-AMR
reported, gated again if it holds.

**Stop condition:** if the go/no-go is not met, the split is removed (as
Task 24b removed MM) and Eq. 7 stays; item 6 on Sedov stays reported.

**Done** (2026-12-29; numbers in `NOTES.md`, "Task 43", and
`vv_catalog.md`, "SP-V's split"). **The stop condition is reached**:
candidate 5 fails the go/no-go on Sedov, and the split is removed.
- [x] Candidate 5 re-validated in place of SP-V (`convergence.py`, `amr_gate.py
      --threads 1`, the frozen binary, logs kept): no step redone in any
      run; `convergence.py`'s gate passes; Sod, Noh, LeBlanc (both
      meshes) and Kidder at their printed digits but Kidder 20 (8.277e-4,
      SP-V 8.276e-4); Saltzman 5.506e-2, 2.777e-2, 1.376e-2 (SP-V
      7.041e-2, 3.104e-2, 1.557e-2); Guderley as Task 40c's to four
      digits; Sedov 30 and 60 5.564e-2 and 3.979e-2 (SP-V 1.043e-1,
      4.842e-2). **Not met:** Sedov 120 2.630e-2 (SP-V 1.896e-2), 39%
      above, its rate from 60 0.60 (SP-V 1.35); and `amr_gate.py` fails
      on Sedov-AMR in Lagrange mode, 2.5096e-2, 1.324x of uniform 120's
      (bound 1.2x; SP-V 0.973x), its only failure: every Sod and
      Woodward-Colella L1 and cell count SP-V's to the printed digits in
      both modes, items 1 and 6 holding where gated (Woodward-Colella
      Euler-AMR 4.5e-14, 2.1e-12). Reported: item 6 on Sedov-AMR 4.1e-5,
      1.8e-11 (SP-V 3.9e-5, 1.8e-6; the layers held, |v_z| did not),
      Sedov Euler-AMR's L1 1.1257e-1 (SP-V 1.0872e-1)
- [x] Sedov 120's loss located: at and behind the shock at every angle
      (mass ahead of r = 1, a deficit over [0.8, 0.98]), against SP-V's
      kept dump of Task 39c; not at the symmetry walls (the mirror
      images), and not a defect found in the code
- [x] The split removed: `src/hydro/{limiter,gradients,scheme}.{hpp,cpp}`
      and `src/io/deck.cpp` as before Task 40c (commit f68e467's parent;
      none changed since), its tests (`test_limiter.cpp`'s split cases,
      `test_driver.cpp`'s split slab and ranks section), `"sp-v-split"`
      rejected by `parse_deck` (tested, as `"mm"`); `scripts/amr_gate.py`'s
      comment, `docs/deck_format.md`, `README.md`, `docs/{decisions,
      vv_catalog,roadmap,NOTES}.md`
- [x] Every SP-V dump byte-identical to the Task 42 build: 14 short runs
      at one thread, 16 dumps and their summary lines (`NOTES.md`, "Task
      43"); every reference dump unchanged (`benchmark.py --repeat 1
      --threads 1`: structured 8 of 8, forest 7 of 7)
- [x] ctest: 204 of 204 in `build/` and `build-serial/`, 209 of 209 in
      `build-mpi/` (Task 40c's four split limiter cases and its slab test
      gone)
- [x] Threads and ranks bit-identical (short runs): Sedov-AMR to t = 0.1,
      Kidder 10 and Woodward-Colella Euler-AMR at 2 and 4 threads, from
      `build-serial/`, on 1, 2 and 4 ranks: 18 of 18 against `build/` at
      one thread

## Task 44 — Decide the v0.5 setups — ✅ DONE
Files: `docs/{decisions,roadmap,vv_catalog,backlog,NOTES}.md`. No code.
Read: paper Secs. 2.3, 4 and 5.1 (the junction caveat, the forest,
spherical hexahedra) and 6.4 in full, Figs. 3 and 27-29 off the rendered
pages; Georges' thesis Secs. 3.5-3.6 (its cube Sedov and eighth-shell
Kidder); `forest.hpp`, `amr.hpp`, the driver's Euler and regrid loop,
`deck_format.md`. Measured: a 3D step's cost and memory, and the cube
Sedov at 20^3 to t = 1 (`NOTES.md`, "Task 44").
- [x] Four questions, settled by Luca (2026-12-29), each the recommended
      option (`decisions.md`, "v0.5 setups"):
  - *DoD item 2:* Kidder on 4 z layers, gated on the slab's numbers to
    their printed digits (so v0.3's bounds hold in 3D); Guderley on 4
    layers at 50 and 100 to t = 0.9, reported.
  - *Genuinely 3D problems:* the thesis's Kidder on the eighth shell
    (gamma = 5/3), gated with v0.3's Kidder bounds; the thesis's Sedov on
    the cube, reported.
  - *Item 6 in 3D:* not gated at round-off; the outcome gated instead
    (item 2's runs equal the slab's to the printed digits); the z layers
    and the eighth sphere's permutation error reported.
  - *Euler's FCR in 3D:* the eighth sphere's Euler-AMR (conservation and
    no step redone gated) and the cube at 40^3 in Euler mode, each
    permutation error beside the Lagrangian run's; more than 10x opens a
    task.
- [x] The eighth sphere: the paper's four blocks (a cube and three
      sectors, Fig. 3), radial tree layers at levels 0-3 at t = 0 (Fig.
      27(a)), resolutions 20 x 64 (the AMR base), 40 x 128, 80 x 256 (the
      paper's Lagrangian mesh); E = 0.106384, r <= 1.2, outflow there;
      each tree's maximum level its initial + 2 (ours: an absolute 5
      would refine around the spike past the comparator); pure Euler not
      run
- [x] The multi-block forest: blocks, each a brick of trees, glued in
      any orientation; a brick stays bit-identical; its own reference
      hashes, written once
- [x] Cost on this machine: a 3D step costs per cell what a slab's does
      (18.6 us at 4 threads, ~3 KB per cell); the gate's runs ~12-15 h at 4
      threads
- [x] Gate wording (`roadmap.md`, "v0.5 gate"): **agreed** by Luca
      (2026-12-29), as proposed. The factors are v0.3's and v0.4's; fixed
      now, before any run, and not changed after seeing results

Tasks (Tasks 45 and 46 need no mesh work, so they come first; 46 brings
the 3D point spike, oracle and metrics that 49-51 reuse):
- **Task 45 — Cylindrical problems in 3D (DoD item 2)**: Kidder 10/20/40
  (forest) and Guderley 50/100 (structured, to t = 0.9) on 4 z layers of
  dr, both orders, decks beside v0.3's; a script (or `convergence.py`
  family) that compares each run's gated numbers with the slab's printed
  digits and reports item 6's two quantities against 1e-11. Kidder
  gated, Guderley reported. No solver change expected: a 3D run that
  differs from its slab beyond the printed digits is a defect in z, traced
  with `--probe` (stop condition as usual). ~2 h of runs, Guderley 100 the
  most — ✅ DONE (below): Kidder's gate met, every number at its printed
  digits (within 4e-11); Guderley equal but order 2 at 100 (L1 at 0.9
  6.160e-2 against 6.155e-2), traced to SP-V's factor at a speed maximum,
  no defect in z, no solver change
- **Task 46 — Sedov on the cube (thesis Sec. 3.5)**: an energy spike at a
  point in 3D (a deck form: a total energy into the cells with a node at
  the point); the spherical Sedov oracle (`gen_oracle_data.py`, ExactPack
  `Sedov(geometry=3)`, E = 0.851072 for the full sphere); the 3D metrics
  in a script (r = |x_c|, L1 over the volume, the densest cell's radius,
  the radial-bin spread, the permutation error by centroid match); 20^3
  and 40^3 at both orders and 40^3 in Euler mode, 80^3 once (~5 h);
  reported against the thesis's Figs. 3.13-3.14 (node crossing on the
  axes, looked for with a connectivity-aware dump or probes) — ✅ DONE
  (below): every run reaches t = 1, the shock within 0.011 of 1,
  permutation error at round-off (Euler's 5.4x the Lagrangian one's,
  within 10x); the thesis's node crossing and non-convex cells reproduced
  in the cells around the origin cell, the same few at every resolution;
  v0.3's cylindrical oracle found wrong at one sample (Luca: regenerate
  it, Task 46b)
- **Task 46b — v0.3's cylindrical Sedov oracle regenerated** (Luca,
  2026-12-30; below): `tests/oracle_data/sedov.json` sampled at
  ExactPack's own points, as `sedov_sphere.json`, so its sample at the
  shock is no longer interpolated across it; v0.3's Sedov table, the
  30x30 ctest's L1, v0.4's Sedov-AMR comparator and ratio re-measured
  and re-printed. Before Task 47, as it corrects published numbers — ✅
  DONE (below): every number that doesn't use the oracle unchanged (all
  24 dumps byte-identical to the last printed), the new L1 Task 46's, no
  verdict changed; Sedov-AMR 0.988x, comparator 1.930e-2; no other oracle
  flawed; Task 22's two values explained (inferred); the split's records
  re-measured from its kept dumps, verdicts standing with smaller margins
- **Task 47 — Multi-block forest**: `Forest` from blocks, each a brick of
  trees, glued conformally in any orientation (a p8est connectivity from
  vertices and tree-to-vertex lists, `p8est_connectivity_complete`); nodes
  found across blocks through p4est's face, edge and corner transforms,
  edges with 3 trees included; a mapping and boundary tags per block
  side; MPI ghosts across blocks. The brick as one block, every forest
  reference dump bit-identical. Tests: two bricks glued with a rotation
  against one brick of the same box (matched by centroid, 1e-10, both
  orders); a three-block quarter disc (the 2D analogue of the eighth
  sphere): a uniform state at rest stays at rest, the GCL, conservation
  across block faces; refinement across a rotated block face; ranks —
  ✅ DONE (below): blocks glued by their corners' names, p4est's
  connectivity from their tree vertices; nodes across blocks by their
  canonical lattice points through p4est's point transforms; the 7
  forest reference dumps and 12 AMR runs bit-identical; two cubes glued in
  each of the 24 rotations are the brick (mesh, scheme and regrid within
  1.6e-15); the quarter disc at rest, closed and conservative; ghosts
  across blocks on 2-4 ranks
- **Task 48 — The eighth-sphere and eighth-shell meshes**: the paper's
  four blocks with our mapping (decided there, symmetric under the six
  permutations of x, y, z), the radial tree layers refined at t = 0
  (levels 0-3), 20 x 64, 40 x 128, 80 x 256; the shell (three sectors, r
  in [0.9, 1], n x 2n x 2n per sector); the deck format. Tests: the
  volumes converging to pi R^3 / 6 and the shell's, the node set mapped
  onto itself by the permutations (to round-off), 3-cell edges only on
  the ray x = y = z, a uniform state at rest staying at rest, the GCL.
  The multi-block reference hashes written once — ✅ DONE (below): the
  layout as planned, shells spherical from s = 4 (Luca, over the draft's
  s = 8); `mesh.layout` decks, Sedov's `sedov_eighth_<n>`; the volumes'
  deficit converging at order 2, permutations bit for bit, at rest and
  the GCL to round-off. Found for Task 50: Sedov at order 2 does not
  converge from 20 to 40 and ends above order 1 there, on every mapping
  tried; not the junction
- **Task 49 — Kidder on the eighth shell (thesis Sec. 3.6)**: `initial.
  kidder` at r = |x_c|, gamma = 5/3, the pressure laws on the spheres;
  10/20/40 at both orders against the gate (item 2), tau_2 reported, the
  junction looked at. If SP-V misses the entropy bound, the task stops
  and reports: its own task, the gate not loosened. ~3.5 h of runs
  **Run: seven of the gate's eight checks pass, order 2's entropy bound
  fails (0.150 at 40)**, stopped there ("Task 49" below, Task 49c)
- **Task 49b — Why order 2 loses to order 1 on the eighth sphere**
  (Luca, 2026-12-31; before Task 50, after Task 49, which the finding
  does not touch: the shell has no cube and held a spherical shock to
  1e-4): Task 48 found Sedov's order-2 L1 rising from 20 x 64 to 40 x 128
  and above order 1's at 40 on every mapping tried, the axes' shock ahead
  and the diagonal's behind, imprinted in the inner region (the cube and
  the blend) early in the blast (`NOTES.md`, "Task 48"). Steps, in order:
  1. 80 x 256 at both orders (~1.5-2 h; Task 50's own runs, the dumps
     kept for it): does the axis-diagonal gap keep growing, or shrink as
     on the cube at 80^3?
  2. Where and when order 2 first departs from order 1: dumps over time
     at both orders, the gap by direction.
  3. The suspects, in throwaway diagnostic builds (never committed):
     order 1 near the origin and order 2 elsewhere; the second-order
     gradients where two symmetry walls meet (the axes, where the shock
     runs ahead, on the cube too).
  Stop condition: 2-3 genuine hypotheses, then report. By outcome: a
  defect, fixed at its root, the full re-validation (~3.3 h), then Task
  50; the mesh, a new mapping, the multi-block hashes rewritten only by
  Luca's decision; a limit of SP-V on this geometry (the paper's own
  caveat), Luca decides: item 3 stays gated and v0.5 waits for a limiter
  task, or item 3's two convergence conditions become reported with the
  reasons recorded (as item 6 in v0.4, Tasks 40c and 43). Not changed in
  passing; even a clean 80 x 256 does not meet item 3 as worded, which
  asks for the fall at each step and order 2 below order 1 at 40 too
  **Done** ("Task 49b" below): the spike's first stage dents the blast at
  both orders and order 2 does not damp the dent; order 2 stays above
  order 1 at 80 too. Luca (2026-12-31): item 3's two convergence
  conditions reported, and the limiter's wall defect its own task (49d)
- **Task 49c — The jet at the shell's junction at order 2** (found by
  Task 49; Luca, 2026-12-31: done, after Task 49b): gate item 2 stays
  open on it.
  Known: at tau_1 the outer junction node is 4.3%, 6.6% and 12.6% too far
  out at 10, 20 and 40; order 1 has no jet; at 10 and 20 the unlimited
  scheme jets as much as SP-V, so the limiter does not cause it there.
  Not known: whether it is the mesh's 3-cell line amplified by the
  compression (the thesis's explanation) or a defect of the order-2
  scheme there. Steps, on 10 and 20 (minutes each), 40 (~4 h) only to
  confirm: (1) dumps over time, the junction's offset against the growth
  expected of a perturbation of the outer face; (2) the order-2 gradients
  and the pressure boundary's control values at the 3-cell line at t = 0,
  against the exact field; (3) by outcome, a root fix with the full
  re-validation, or, if it is the mesh, Luca decides on item 2
  **Done** ("Task 49c" below): the mesh's truncation error amplified by the
  flow's own instability, no defect to fix; item 2's entropy bound
  gated away from the junction (Luca, 2027-01-02)
- **Task 49d — SP-V's mirror images at symmetry walls** (found by Task
  49b; Luca, 2026-12-31: done, before Task 50): the velocity limiter's
  controls also take, across each set of Symmetry walls holding a node
  shared by c and c', the mirror image of V_c' for each c' of C(P(c)), c
  included (the remap's stencil rule, `src/remap/remap.cpp`), for walls
  anywhere, on ranks too. Tests: Sedov on an octant against the full cube
  at order 2, equal to round-off (2.4e-2 apart today); no Symmetry wall,
  no change, bit for bit. Known from the screen (`NOTES.md`, "Task 49b"):
  Noh 31% better, Sedov 30 32% better, **Sedov 60 18% worse**, Kidder and
  Guderley's L1 unchanged, the eighth sphere's order-2 L1 4% and 8% worse
  at 20 and 40; not screened: Sedov 120, Saltzman, Sod, LeBlanc, AMR. Full
  re-validation (~3.3 h). Stop and report if a gate fails; the reference
  hashes rewritten only by Luca's decision. Proposed before Task 49c, so
  that the jet is studied on the final limiter
  **Done** ("Task 49d" below): kept, Sedov 120 58% worse included, and the
  AMR gate's Sedov comparator re-measured (Luca, 2027-01-01)
- **Task 49e — Why order 2 overshoots at the start of a point blast** (found
  by Task 49d; Luca, 2027-01-01: added; proposed before Task 50, whose
  order-2 runs it may change). Known (`NOTES.md`, "Task 49d" and "Task
  49b"): with SP-V's mirror images the 2D blast is 0.83%, 0.58% and 0.37%
  too far out at 30, 60 and 120, and order 2's L1 is above order 1's on the
  cube at 20 and level at 40, and above it on the eighth sphere at 40 and
  80. Not the source's width (the same source on finer meshes tends to the
  exact radius), not the walls; on the eighth sphere not the limiter
  (unlimited too) and made inside r ~0.5. Not known: what in the order-2
  step makes it. Steps, on Sedov 30 and the fixed source to t = 0.1
  (seconds to minutes each): (1) the blast radius and the
  kinetic/internal split over time, orders 1 and 2, unlimited too; (2)
  which part does it, by switches: the reconstruction of P, of V, the
  predictor-corrector, dt (CFL halved), the near-rest rule and the entropy
  limiter in the first cells; (3) check that the 3D cube has the same
  cause; (4) by outcome, a root fix that hurts no other test, with the full
  re-validation, or the finding recorded and Luca decides. Stop
  condition: no cause isolated after step 2, stop and report
  From Task 49c (`NOTES.md`, "Task 49c"), for step 2:
  - *A switch that reduces the overshoot is not yet the cause:* it may only
    add damping. There, the exact velocity gradient cut the jet sixfold, but
    by damping every perturbation (mode l = 16 grew 8.9 against the exact
    27.3). So check each such switch's dissipation too, e.g. on a smooth flow
    with a known answer (Taylor-Green's error, Kidder's mode growth), and
    against order 1, which hides the overshoot the same way
  - *A test that did separate the cause:* subtract the scheme's truncation
    error on the exact state, everywhere or in some cells only. Here it needs
    a resolved exact state, so not the one-cell source's first steps
  - *The diagnostic build* to start from: `build/kidder_shell/diag/`
    (git-ignored; `scheme.patch`, `driver.patch`, `build.sh`, whose paths
    point to a deleted-at-reboot scratch folder and need changing). Usable
    on Sedov: `DIAG_ITER` (gradients iterated on the second-order solution)
    and `DIAG_LS` (1: least-squares velocity gradient, 3: pressure too);
    `DIAG_EXACT`, `DIAG_TWIN`, `DIAG_MODE` and `DIAG_SEED` are Kidder's only
  - *Known, not scheduled:* SP-V's velocity gradient is wrong by O(1) at
    prescribed-pressure faces (radial part 0.64 of the exact one in Kidder's
    shell). Sedov has no such face, so it is not a suspect here; no harm to
    any result shown
  **Done** ("Task 49e" below): the O(h) offset of a captured shock, which
  order 1's dissipation hides; no defect found, no solver change
- **Task 49f — Why order 2's L1 is above order 1's on the Sedov cube at
  20** (found by Tasks 49d and 49e; Luca, 2027-01-02: added, before Task 50,
  whose order-2 runs, and Task 51's, a defect here would make to be redone).
  Known: 1.495e-1 against 1.383e-1 at 20, level at 40 (1.013e-1 against
  1.016e-1); before Task 49d's mirror images order 2 was below at both
  (1.259e-1, 9.327e-2). Not the radius: both orders' blast is 1.7% too far
  out at 20 (Task 49e). On the eighth sphere order 2 is above at 40 and 80,
  where the first stage leaves a dent it does not damp (Task 49b); not
  tested on the cube. Steps:
  1. From dumps at 20 and 40, both orders: the L1 split by radius (ahead of
     the shock, the peak, behind it) and by direction (axes, face
     diagonals, the cube's diagonal). Minutes
  2. By outcome, on 20^3. Uneven by direction: Task 49b's dent, and whether
     the mirror images in the origin cell enlarge it. Even in all
     directions: the peak's height and width, and whether the L1 penalises a
     sharper peak slightly out of place more than a smeared one
  3. The cause checked on the eighth sphere at 20 x 64
  4. By outcome: a defect, fixed at its root with the full re-validation
     (~3.3 h); otherwise the finding recorded and Luca decides
  Stop condition: no cause isolated after step 2, stop and report.
  To start from: order 2's dumps since Task 49d in `build/reval49d/cube/`
  (its `ref` ones are the initial mesh), order 1's at 20 in
  `build/sedov_blast/cube/`; order 1's at 40 is to be re-run (order 2's took
  27 min),
  `build/sedov_eighth/` (order 2's dumps there are from before it) and
  `build/sedov_blast/diag/` (git-ignored; Task 49e's patches, `cube.py`;
  the paths in `build.sh` and some scripts point to a scratch folder and
  need changing). A switch that lowers the L1 may only add damping (Task
  49c's note under 49e)
  **Done** ("Task 49f" below): order 2's front is further out (Task 49e's
  offset) and its thin shock pays for it in full; no defect found, no solver
  change
- **Task 50 — Sedov on the eighth sphere, uniform**: 20 x 64, 40 x 128,
  80 x 256 at both orders against the gate (item 3, its convergence
  conditions reported since Task 49b); Fig. 29's left panel for parity.
  ~3 h of runs (80 x 256 took 2.4 h at order 2 in Task 49b, beside other
  runs). After Task 49d: order 1's dumps in `build/sedov_eighth/` can be
  reused, order 2's cannot. Added by Luca (2027-01-02, after Task 49f),
  reported beside the plain L1, no gate changed: the front's offset (the a
  that gives the lowest L1 against the exact profile with its shock at
  R (1 + a)) and the L1 there; `shift.py` in `build/sedov_cube49f/diag/`
  (git-ignored) measures both, to be moved into the task's script
- **Task 51 — Sedov-AMR on the eighth sphere**, both modes: each tree's
  maximum level its initial + 2 (a deck key), coarsening down to level 0;
  Lagrange-AMR Ao2 gated, Adiff reported; Euler-AMR with both criteria
  reported, conservation and no redo gated, the FCR's counters and
  permutation error. ~3-6 h of runs. Added by Luca (2027-01-02): Task 50's
  offset and L1 there, reported too, against the uniform mesh of the finest
  level, to check that the offset follows the cell size at the shock. In 2D
  it does in Lagrange mode (`shift2d.py`, same folder, Task 49d's dumps):
  Sedov-AMR, 30 x 30 with two levels, offset +0.15%, L1 0.0298, there 0.0179;
  uniform 120 the same +0.15%, 0.0306, 0.0177. Euler-AMR +0.70%, 0.1101,
  0.0591
- **Task 52 — v0.5 acceptance**: the gate on the final build; threads,
  the build without OpenMP and ranks bit-identical on short runs; the
  brick decks' hashes unchanged (forest and structured); `make_report.py`
  extended with the v0.5 tables and figures (after the paper's Figs.
  28-29 and the thesis's 3.13-3.19); README and roadmap

## Task 45 — Cylindrical problems in 3D (DoD item 2) — ✅ DONE
Files: `decks/convergence/{kidder_z4_{10,20,40},guderley_z4_{50,100}}.json`
and `scripts/cylindrical_3d.py` (new); `scripts/convergence.py` (`run_one`
takes a deck family and keeps each run's log); `tests/unit/test_driver.cpp`
(a new ctest); `docs/{deck_format,vv_catalog,roadmap,backlog,NOTES}.md`,
`README.md`. No solver change.
- [x] Decks: the slab decks with 4 cells in z, each the slab's thickness
      (dr), the dumps and outputs renamed; Kidder on the forest, Guderley
      on the structured mesh, as their slabs
- [x] `scripts/cylindrical_3d.py`: runs each family on its slab and on 4
      layers (`--meshes`, `--problems`, `--sizes`, `--orders`, `--work
      --reuse` to run selections side by side and read them all), prints
      every number of both beside `vv_catalog.md`'s digits and their
      unrounded relative difference, each run's steps redone and
      entropy-limited cell-stages (from its log), and item 6's two
      quantities on the 4-layer runs, worst over the dumps, against 1e-11
      (z columns by index on the structured mesh, by centroid on the
      forest); runs `convergence.py`'s Kidder gate on the 4-layer runs;
      exit 0 iff Kidder's gated numbers match
- [x] The 20 runs (2 h 32 min of wall, `NOTES.md`): **the gate item is
      met**. Kidder: every number of the 4-layer runs equal to the
      slab's and to the printed digits, within 4e-11 unrounded (order
      2's entropy at 40); `convergence.py`'s Kidder gate passes on them;
      item 6 within 1e-11 on every run (worst 9.6e-12, 6.1e-12 at 40,
      order 2). Guderley (reported): equal at order 1 and at 50 (within
      6.4e-11; item 6 at 50, order 2, 7.7e-12 and 5.2e-10); order 2 at
      100 not: L1 at 0.9 6.160e-2 against 6.155e-2, peak 75.50 against
      75.48, ring spread 2.68 against 2.33, 15431 steps against 15044,
      item 6 3.7e-5 and 1.8e-3. No step redone in any run
- [x] Guderley 100's departure traced (`--probe`, a diagnostic scratch
      build printing Eq. 7's factors, control runs; `NOTES.md`): at
      cells behind the shock that are the fastest of their x-y stencil
      the slab's chi_V is exactly 0, the 4 layers' the round-off of their
      z neighbours' speeds over the cell's own extrapolations, up to
      6.7e-6, different in each layer: SP-V's amplification of round-off
      across layers (Tasks 40b, 43; Eq. 7 stays). The slab with its
      round-off moved (shifted in z, in full at 50 and 100; its sector
      rotated, to t = 0.2) keeps every printed number, within 1.6e-13 to
      t = 0.7; planar Noh at order 2 behaves alike on 4 layers in y and
      in z. No defect in z, so no solver change; Guderley stays reported
- [x] ctest "Kidder 10 on 4 z layers is its slab" (both orders, cell by
      cell, 1e-11; measured 1.4e-13 at worst); ctest 205 of 205 in
      `build/`

## Task 46 — Sedov on the cube (thesis Sec. 3.5) — ✅ DONE
Files: `src/io/deck.{hpp,cpp}`, `src/app/driver.{hpp,cpp}` (the point
spike); `decks/spherical/sedov_cube_{20,40,80}.json` and
`scripts/spherical_3d.py` (new); `scripts/gen_oracle_data.py` and
`tests/oracle_data/sedov_sphere.json` (new); `tests/unit/test_driver.cpp`;
`docs/figures/sedov_cube.png` (new);
`docs/{deck_format,decisions,vv_catalog,roadmap,backlog,NOTES}.md`,
`README.md`.
- [x] `initial.energy_spike`'s point form, `"energy"`: the total energy
      into the cells with a node at the point (to 1e-12 of the box
      size), exactly one of it and `energy_per_length`; the line source
      unchanged, every existing deck bit-identical. Tests: the parse, and
      the corner cell or the 8 cells around a node of a 4^3 forest
      holding it, a point on a node's line but not at a node refused
- [x] `sedov_sphere.json`: ExactPack `Sedov(geometry=3, eblast =
      0.851072)` at t = 1, at its own 3001 evaluation points on [0, 2.1]
      (it interpolates between them, across the shock otherwise); the
      mass inside the shock within 2e-5 of 4/3 pi r_s^3
- [x] `scripts/spherical_3d.py`: the cube's runs (20^3 and 40^3 both
      orders, 40^3 Euler, 80^3 order 2 with `--sizes 80`), each with a
      one-step run of its deck to t = 1e-14 that places nodes and cells in
      the brick's lattice (the forest's order depends only on the mesh;
      at 1e-9 the spike's nodes, given a velocity at once by the nodal
      solver, moved 1.3e-6 h at 80^3, past the lattice check);
      L1 over the volume and its rate, shock, peak, radial-bin spread,
      the permutation error (cells matched by centroid to 1e-8 of 1.2,
      cells without an image counted), the axis rows against the
      diagonal, and on the Lagrangian runs the crossed and non-convex
      faces of each symmetry plane, the cells with a non-positive corner
      volume and the nodes out of order along each axis; Euler's
      permutation error over the Lagrangian 40^3's against 10x; `--plot`
      (the thesis's Figs. 3.13-3.14); exit 0 iff every run reaches t = 1
- [x] The runs (`vv_catalog.md`, "Sedov on the cube"; `NOTES.md`): every
      run reaches t = 1, no step redone, no entropy-limited cell-stage.
      Shock 0.989-1.000, order 2 below order 1 at 20 and 40 (L1 1.259e-1
      and 9.327e-2 against 1.383e-1 and 1.016e-1, rates 0.43-0.44); at
      80^3, order 2, the shock at 0.9998, peak 5.97, L1 5.579e-2 (rate
      0.74 from 40). Permutation error 2e-14 to 1.2e-13 (round-off,
      growing with the steps); Euler's 2.5e-13, 5.4x
      the Lagrangian run's: within 10x, no task. The thesis's flaws
      reproduced: on each axis the origin cell's far corner ends beyond
      the next node (20^3, order 2: 0.6430 against 0.6302), a crossed
      face on each symmetry plane on either side of its diagonal, 2-3
      non-convex faces at 45 degrees, 10-16 cells with a non-positive
      corner volume, all around the origin cell and the same counts at
      20, 40 and 80 (order 2)
- [x] Found: v0.3's `sedov.json` has its sample at r = 1 interpolated
      across the shock (2.46 for ~6), so v0.3's printed Sedov L1 are 0-5.5%
      low (120: 5.227e-2 and 1.896e-2 against 5.437e-2 and 1.930e-2) and
      v0.4's Sedov-AMR ratio is 0.988x, not 0.973x; no verdict changes.
      Left as it is: **open for Luca**, whether to regenerate it (and
      re-print those numbers) in a task of its own. Luca (2026-12-30):
      regenerate it before Task 47, Task 46b below
- [x] The MPI ranks test's deck list: Task 45's `kidder_z4_<n>` added
      (missing, so that test's own check would fail), and the cube decks;
      their sections pass in `build-mpi/`. ctest 206 of 206 in `build/`

## Task 46b — v0.3's cylindrical Sedov oracle regenerated — ✅ DONE
Decided by Luca (2026-12-30): fix the flaw Task 46 found, in a task of its
own, before Task 47. ExactPack's Sedov (`_run`) evaluates on its own grid,
3001 points on [0, max(r)], and interpolates linearly to the points asked
for. `sedov.json` asks every 0.001 on [0, 1.7] (its grid every 5.7e-4),
so its sample at r = 1, between the last grid point behind the shock (at
1.0000005) and the first ahead, is 2.46 where the solution is 6.00. Every
L1 against it is low in the cells whose centroid radius is in (0.999, 1]:
measured in Task 46 on Task 39c's dumps against a profile at ExactPack's
own points (`NOTES.md`, "Task 46"), v0.3's Sedov L1 order 1 1.664e-01,
1.161e-01, 5.437e-02 (+0.0, +1.95, +4.02%), order 2 1.101e-01, 5.027e-02,
1.930e-02 (+5.54, +3.83, +1.80%), rates 0.52, 1.09 and 1.13, 1.38;
v0.4's Sedov-AMR (Ao2) 1.9070e-2, 0.988x the uniform 120's instead of
0.973x (bound 1.2x). No gate verdict changes on those numbers.

Files: `scripts/gen_oracle_data.py`, `tests/oracle_data/sedov.json`,
`tests/unit/test_driver.cpp`, `scripts/{convergence,amr_gate}.py` (the
comparator and docstrings; any other reader only if it assumes the
0.001 spacing), `docs/figures/` (the Sedov figures that draw the exact
profile), `docs/{vv_catalog,decisions,roadmap,backlog,NOTES}.md`,
`README.md` (its Sedov-AMR ratio). No solver change.
- [x] `gen_sedov`: sampled at ExactPack's own points,
      `linspace(0, 1.7, 3001)`, as `gen_sedov_sphere`, with its checks:
      the density rises monotonically behind the shock to within 0.1 of
      6 at the last sample before it, and the mass inside the shock
      against pi r_s^2 (full plane, the trapezoid closed with 6 at the
      shock), printed. The shock still the one jump. The description
      says how it is sampled. Both through `sedov_at_own_points`:
      5.966 at 0.9996, the mass within 1.1e-5; `sedov_sphere.json`
      regenerated byte-identical; the old file equal to the new profile
      at its samples to 9e-16 but at r = 1
- [x] Every other ExactPack oracle checked for the same flaw (a sample
      between two of the solver's own grid points across a jump):
      Guderley's 3001 points on [0, 3] are likely its own grid already;
      Sod, LeBlanc and Noh are evaluated pointwise, to confirm. A flawed
      one is fixed the same way here and its numbers re-measured and
      re-printed like Sedov's. None flawed: Guderley an ODE per point,
      Noh and Saltzman closed forms; Sod and LeBlanc not pointwise
      (`IGEOS_Solver` interpolates from its own grid) but it adds the
      points asked for to that grid, so every sample is a grid point;
      `--check-oracles` 2.2e-13, 0, 0, 1.1e-11
- [x] Readers unchanged but checked: `convergence.py`'s `oracle_profile`
      and the ctest's `exact_at` interpolate between samples except across
      `jumps`, so the finer grid needs no change; `convergence.py`'s
      docstrings ("every 0.001", "10 per cell of the 120 mesh") updated
- [x] The ctest "cylindrical Sedov at both orders, 30x30" checks the L1
      within 2%: order 2's 0.1043 becomes ~0.1101 (+5.5%), so it is
      re-measured and updated with its comment; order 1's 0.1664 should
      stay. Shock and peak don't use the oracle. Measured 0.110071 and
      0.166418, shock and peak unchanged
- [x] Re-validation on a frozen binary, logs kept (a `--hydro-run`
      wrapper): `convergence.py --problems sedov` (30, 60, 120, both
      orders; ~2.5 h, 120 order 2 the longest) beside `amr_gate.py`,
      both modes (it has `--skip-sedov` but no Sedov-only switch, so the
      whole gate: ~3.3 h side by side, as in Task 39c). The solver is
      unchanged since these numbers were last printed (Tasks 45-46 kept
      every existing deck bit-identical), so every number that doesn't
      use the oracle (shock, peak, spread, steps, cell counts) must
      equal the printed one, and the new L1 must equal Task 46's
      measurement above at the printed digits; a difference is a
      finding, traced before anything is re-printed. Done in 2 h 8 min
      (`convergence.py` keeps its logs since Task 45, so no wrapper): the
      6 convergence dumps byte-identical to Task 41's, the 18 gate dumps
      to Task 42's, so every number without the oracle is the printed
      one; the L1 Task 46's (order 2 1.101e-01, 5.027e-02, 1.930e-02);
      Sedov-AMR Ao2 1.9070e-2 (0.988x), Adiff 1.9300e-2, Euler-AMR
      1.1003e-1 (5.70x); both gates pass, no step redone
- [x] Re-printed, each with a dated line saying why: `vv_catalog.md`'s
      summary table (Sedov rows) and its Sedov section's table and rates
      (Task 46's note there replaced); the v0.4 AMR gate tables' Sedov
      rows (the comparator, Ao2's ratio, Adiff and Euler-AMR's reported
      numbers); `README.md`'s "Sedov-AMR 0.973x"; the comparator 1.896e-2
      in `amr_gate.py` (`SEDOV_UNIFORM_120_L1`), `roadmap.md` (v0.4 gate)
      and `decisions.md` (the AMR gate's comparator): the value
      corrected, the gate's wording (1.2x v0.3's uniform 120 at order 2)
      unchanged. Also the v0.3 gate list's ranges (order 1's rates
      0.52-1.09, Sedov's order ratio 1.5-2.8x) and `README.md`'s 1.5-2.8x
      and the split's 17% and 30%
- [x] Two old explanations corrected in `vv_catalog.md`: Task 22's
      listed L1 1.101e-01 (30, order 2) and 1.161e-01 (60, order 1),
      put down to a mis-copy and a transcription slip, are the values
      against the correct profile (Task 46's match them to the digit):
      Task 22's throwaway check likely evaluated ExactPack without the
      interpolation. Confirmed from git history if its script is there,
      else said to be inferred. Inferred (one commit of `sedov.json`, no
      script): not ExactPack at the centroids (1.153e-01 at 60), but an
      oracle every 0.001 on [0, 1.2], whose grid has a point at r = 1,
      gives both to the digit
- [x] Records of removed experiments stay as measured, each annotated
      once as measured against the old oracle: `decisions.md`'s limiter
      records (the split's Sedov 120 +25% and +39%, SP-V's 0.973x) and
      `vv_catalog.md`'s Task 40c/43 tables (Sedov 30/60/120, Sedov-AMR
      1.196x and 1.324x). Each compared candidates against the same
      oracle, so its verdict stands, and the split is gone (Task 43), so
      they cannot be re-run. Its dumps were still in scratch, so
      re-measured too: Sedov 120 +17% and +29.5% (from 25% and 39%),
      Sedov-AMR 1.128x and 1.224x (still over 1.2x); the split's L1 fall
      with the oracle, SP-V's rise. Also annotated: `decisions.md`'s
      near-rest threshold sweep and Task 23b's boundary-values trial,
      and `vv_catalog.md`'s threshold table
- [x] Figures that draw the exact Sedov profile redrawn
      (`profiles_sedov_120.png`, `sedov_amr.png`, and
      `convergence_v0.3.png` if its Sedov L1 change), from the
      re-validation's dumps. All three; the v0.3 figure with the other
      families from Task 41's kept dumps (read, not run)
- [x] `decisions.md`, "v0.3 test problems": the oracle line amended, as
      Task 46 did for `sedov_sphere.json`; `NOTES.md` entry
- Out of scope: any solver or limiter change; the v0.3/v0.4 gates' wording
- **Stop condition:** a re-validation number that doesn't use the oracle
  differs from the printed one (the dumps are not the ones last printed),
  or a gate verdict changes: report to Luca before re-printing anything

## Task 47 — Multi-block forest — ✅ DONE
Files: `src/forest/{forest.hpp,forest.cpp}`; `src/amr/{amr.hpp,amr.cpp}`
and `src/app/driver.cpp` (regrid and repartition lose their `spec`);
`tests/unit/{test_blocks.cpp,block_layouts.hpp}` (new),
`tests/unit/CMakeLists.txt` (flagged: the new test file),
`tests/unit/test_partition.cpp` (multi-block cases),
`tests/unit/test_amr.cpp` (call sites); `docs/{decisions,backlog,
roadmap,NOTES}.md`, `README.md`. No solver change, no deck change (Task
48 brings the decks).
- [x] `forest::Block`: a brick of trees, its 8 corners named; blocks
      whose sides (edges, corners) carry the same names are glued there,
      in whatever orientation the names give; a position (mapping) per
      block, a boundary tag per side no other block shares. `Forest(nx,
      ny, nz)` is one block named 0-7, unchanged API
- [x] p4est's connectivity from the blocks: one vertex per point of each
      block's tree lattice, shared through the names (a point on a box by
      its corner, edge or side names and distances), tree-to-vertex
      lists, `p8est_connectivity_complete`; each block's trees along the
      curve of p4est's brick of its counts, block after block (so a brick
      keeps its trees). Checked: sides two blocks share go round in
      opposite senses (a mirror image throws), and p4est's transforms of
      each shared vertex reach exactly its names' vertices.
      `p8est_connectivity_is_valid` dropped: ~n^2 on a brick of n trees
      (1.3 s at 30^3)
- [x] Nodes across blocks: each block's lattice its own, the lattices side
      by side along x (`LatticePoint` unchanged, a brick's points too); a
      point on a part another block shares named by its lowest lattice
      point, found through `p8est_coordinates_transform_face/_edge/
      _corner` from each tree that holds it (`Forest::canonical`), the
      eighth sphere's 3-tree junction edge included. Faces by their
      center's canonical point; boundary faces where p4est has no tree
      across, tagged by their block side; the leaf across a block side
      (coarser test, an external face's owner on several ranks) from
      `p8est_quadrant_face_neighbor_extra`, in its own frame
- [x] `mesh()` and `refine(level_at)` place by the blocks' positions;
      `mesh(spec)`, `refine(spec, ...)` stay a one-block forest's
- [x] AMR across blocks: `amr::regrid` finds a cell's lattice points by
      their canonical points, places a refined child's corners by its
      offset in its parent; regrid and repartition build the new mesh
      with `mesh()` (its positions were never read) and lose `spec`
- [x] The brick as one block: the 7 forest reference dumps bit-identical
      (`benchmark.py --producer forest --repeat 1 --threads 1`), the
      structured 8 of 8 too; the AMR decks' short runs (Sedov, Sod,
      Woodward-Colella; Lagrange and Euler; Ao2 and Adiff: 12 runs, up to
      220 regrids each) byte-identical to the build before
- [x] Tests (`test_blocks.cpp`, "[blocks]"): two cubes glued in each of
      the 24 rotations (every side of the second at the glued face, in
      each orientation) are the brick of the same box, uniform and refined
      across the glued side (cells by centroid, nodes, faces, tags,
      hanging nodes on it); the scheme 30 steps at both orders on them
      against the brick, within 1e-10 (measured 4.4e-16); a regrid across
      the rotated face (Alg. 2, item 3, Alg. 1 on it) against the brick's
      in 5 rotations, within 1e-12 (measured 1.6e-15); the three-block
      quarter disc: 3 cells at its junction edge, its counts, volume and
      tags; a uniform state at rest stays at rest at both orders, uniform
      and refined around the junction (1.1e-16); n_cp = dV/dx_p at every
      corner of cells on the glued sides (GCL); the forces balance at every
      interior node, the glued sides' and their hanging nodes included,
      both orders; the closed disc conserves mass, volume and energy;
      bad blocks throw
- [x] Ranks (`test_partition.cpp`, "[mpi]", 2, 3 and 4 ranks): the glued
      cubes and the quarter disc, random levels, each rank's mesh the
      whole one's bit for bit, ghosts and external faces across blocks
      reached; a regrid and repartition of either (48 seeds, every
      rotation) the whole forest's regrid bit for bit
- [x] Cost (`NOTES.md`): a brick's construction 0.69 s at 40^3 (was 0.14),
      its `mesh()` ~5% slower (2.35 s against 2.24 at 40^3)
- [x] ctest: 217 of 217 in `build/` and `build-serial/` (10 new
      "[blocks]" cases, 1 new "[mpi]"), 222 of 222 in `build-mpi/` (the
      "[mpi]" tests on 2, 3 and 4 ranks and the "[ranks]" decks among them)
- **Accepted by Luca (2026-12-30)** as delivered: regrid and repartition
  without `spec`, `p8est_connectivity_is_valid` dropped for the two
  checks above, a brick's construction 0.69 s at 40^3

## Task 48 — The eighth-sphere and eighth-shell meshes — ✅ DONE
Files: `src/forest/{layouts.hpp,layouts.cpp}` (new), `src/forest/
{forest.hpp,forest.cpp}` (`refine_trees`, `kMaxLevel`),
`src/forest/CMakeLists.txt`; `src/io/{deck.hpp,deck.cpp}`,
`src/app/{driver.hpp,driver.cpp}` (`mesh.layout`);
`decks/spherical/sedov_eighth_{20,40,80}.json` (new);
`tests/unit/test_layouts.cpp` (new), `tests/unit/CMakeLists.txt`
(flagged: the new test file), `tests/unit/test_driver.cpp` (the deck's
tests, the ranks table); `scripts/benchmark.py` (`--producer blocks`),
`tests/reference_dumps/blocks/hashes.json` (new); `docs/{deck_format,
decisions,backlog,roadmap,NOTES}.md`, `README.md`. No solver change.
Resumed after the first session's crash (`NOTES.md`): its draft test
refined to level 19, which this p4est allows (`P8EST_QMAXLEVEL` 29, not
18), and the OOM killer took the editor down.
- [x] `forest::eighth_sphere(R, 20 2^k)`: the cube [0, R/20]^3 (one tree
      at level k) and three sectors, each a radial stack of 5 trees at k,
      k + 1, k + 2, k + 2, k + 3 (1948 8^k cells), every block
      right-handed, a cyclic permutation of space taking each sector to
      the next. The mapping: spherical shells from s = 4 base cells out,
      equiangular across each sector; from the cube's face to the sphere
      s = 4, straight lines. **Spherical from s = 4 decided by Luca
      (2026-12-31)** over the draft's s = 8 (shells bulging 10% along the
      diagonal at s = 4; Sedov's order-2 L1 8-9% larger) and s = 2 (cells
      thinned to 0.27 a at the cube's corner, 40% more steps)
- [x] `forest::eighth_shell(r0, r1, n)`: the three sectors, n x 2n x 2n
      cells each (trees n / 2^k x 2n / 2^k x 2n / 2^k at level k),
      radii uniform, the same directions; `make_forest` refines each tree
      to its level (`Forest::refine_trees`); tags in the box's side slots
      (planes x, y, z = 0 in x_min's, y_min's, z_min's; outer sphere
      x_max's; inner y_max's)
- [x] The deck format (`deck_format.md`): `mesh.layout` (`eighth_sphere`
      with `radius`, `eighth_shell` with `r_inner`, `r_outer`; `cells`
      along a radius), `mesh`'s only key, always a forest; its sides
      `x_min`, `y_min`, `z_min`, `outer`, `inner` in `boundaries`; a point
      spike only; no `amr` (Task 51), Kidder's profile not yet (Task 49).
      Sedov's decks `decks/spherical/sedov_eighth_{20,40,80}.json`
- [x] Tests (`test_layouts.cpp`, "[layouts]"): blocks, levels and cell
      counts; valid closed meshes, every boundary face's nodes on its
      tag's surface; the volumes' deficit converging at order 2 (ratios
      3.993, 3.998), the eighth sphere's at 20 2^k equal to the shell's at
      n = 4 2^k to 1e-9 (the same faceting); the six permutations mapping
      nodes, cells, faces and tags onto themselves bit for bit; 3-cell
      edges only along the junction ray (and, on the sphere, the cube's 3
      edges at its corner, where the cube and two sectors meet: the
      backlog's wording missed them); at rest 10 steps at both orders
      (1.2e-16); the GCL at every corner (8.0e-13); bad layouts throw.
      `test_driver.cpp`: the decks parsed and refused key by key, the
      deck's mesh the layout's forest's bit for bit, the spike in the
      origin's cube cell, Sedov 20 x 64 to t = 1 at order 1 and to 0.1 at
      order 2: mass and energy conserved (8e-15), the permutation error
      round-off (9.4e-15), the densest cell within 0.05 of t^(2/5)
- [x] Threads and builds: Sedov 20 x 64 at order 2 to t = 1, and 40 x
      128 at order 2 to t = 0.05 (206 steps), byte-identical at 1, 2 and 4
      threads and from the build without OpenMP; ranks in ctest (below)
- [x] Reference hashes (`benchmark.py --producer blocks`), written once:
      `tests/reference_dumps/blocks/hashes.json`, Sedov on the eighth
      sphere at 20 x 64, both orders, and 40 x 128 at order 2, 3 repeats
      each (397 s for 40 x 128); the brick's forest reference 7 of 7
      unchanged
- [x] Found for Task 50, recorded (Luca, 2026-12-31): on every mapping
      tried, Sedov's order-2 L1 rises from 20 x 64 to 40 x 128 (0.089 to
      0.093 with s = 4) and is above order 1's at 40 (0.075), which gate
      item 3 forbids; the axes' shock runs ahead (1.008) and the
      diagonal's behind (0.987). Not the junction (a shock driven out
      through the eighth shell stays spherical to 1e-4 at both orders);
      something at order 2 in the inner region, not resolved here
- [x] ctest: 231 of 231 in `build/` and `build-serial/` (9 new
      "[layouts]" cases, 5 new deck cases), 236 of 236 in `build-mpi/`
      (the three `sedov_eighth` decks in the ranks test on 1, 2 and 4
      ranks)

## Task 49 — Kidder on the eighth shell (thesis Sec. 3.6) — run; stop condition reached (gate item 2 not met: order 2's entropy; the jet is Task 49c, after 49b)

Files: `src/io/deck.{hpp,cpp}`, `src/app/driver.{hpp,cpp}`;
`decks/spherical/kidder_shell_{10,20,40}.json`, `scripts/kidder_shell.py`
(new); `tests/unit/test_driver.cpp`; `docs/{deck_format,vv_catalog,
decisions,backlog,roadmap,NOTES}.md`, `docs/figures/kidder_shell.png`
(new), `README.md`. No solver change.
- [x] `initial.kidder` on `mesh.layout` `eighth_shell`: r = |x_c|, the
      shell's radii from the layout, the exact density h^-3 rho_0(r / h);
      an eighth sphere is refused. The pressure laws needed no change
- [x] Tests (`test_driver.cpp`): the decks parsed and refused; the
      profile and exact solution at gamma = 5/3; 10 x 40 to tau_1 at both
      orders against its recorded numbers, mass and permutations to
      round-off; the three decks in the ranks test
- [x] 10, 20 and 40 at both orders to tau_1, against gate item 2
      (`vv_catalog.md`, "Kidder on the eighth shell"): **not met**. Order
      2's max |P / rho^gamma - 1| at 40 is **0.150** (bound 1e-2), and
      grows with resolution. The other conditions hold: L1 falls, order 2
      below order 1, radii at 40 within 0.40% (order 1) and 0.02% (order
      2), order 2's rate 1.47 above order 1's 0.84
- [x] The junction looked at: a jet at its outer end at order 2, none at
      order 1; as large without the limiter at 10 and 20 (`NOTES.md`)
- [x] tau_2 reported, at 10 and 20 (40 not run): order 1 reaches it;
      order 2 stops before it, the nodal solver not converging, at t =
      0.2464 (10) and 0.2444 (20)
- [x] Threads (1, 2, 4), ranks (1, 2, 4) and the build without OpenMP:
      identical dumps on the new decks, cut short
- [x] ctest: 235 of 235 in `build/` and `build-serial/`, 240 of 240 in
      `build-mpi/`
- [x] Gate item 2: met with the entropy condition Luca changed in Task 49c

## Task 49b — Why order 2 loses to order 1 on the eighth sphere — ✅ DONE

Files: `docs/{NOTES,backlog,roadmap,decisions}.md`. No source change (the
diagnostic switches are patches in `build/sedov_eighth/diag/`).
- [x] Step 1, 80 x 256: the axis-diagonal gap shrinks (1.7% at 40, 1.1% at
      80) and order 2's L1 falls (0.0934 to 0.0588), still above order 1's
      (0.0467). The family's dumps kept for Task 50 (`build/sedov_eighth/`)
- [x] Step 2: at 40 both orders have the diagonal ~5% ahead at R = 0.3;
      order 1 damps it, order 2 overshoots to the axes ahead by R = 0.5
- [x] Step 3: made inside r ~0.5 (order 1 there and order 2 outside: L1
      0.0530 at 40, below order 1's 0.0750); not the propagation (a round
      start stays round), not the limiter (none: 0.0981), not the walls
- [x] Found: SP-V's velocity controls lack the mirror images at symmetry
      walls, so at order 2 an octant is not the full domain (2.4e-2 in
      density; 1.4e-13 with them). Not the cause here
- [x] Decided by Luca (2026-12-31): gate item 3's two convergence
      conditions, which fail at 40 and 80, reported, not gated
- [x] Decided by Luca (2026-12-31): the mirror images in SP-V are a task of
      their own, before Task 50 (Task 49d)

## Task 49d — SP-V's mirror images at symmetry walls — ✅ DONE (Sedov 120 58% worse, kept by Luca; AMR comparator re-measured)

Files: `src/bc/walls.{hpp,cpp}` (new), `src/bc/CMakeLists.txt`,
`src/remap/remap.cpp`, `src/hydro/{limiter,scheme}.{hpp,cpp}`,
`src/hydro/hydro.hpp`, `src/app/driver.cpp`;
`tests/unit/test_{limiter,driver}.cpp`; `scripts/amr_gate.py` (comparator);
`docs/{NOTES,backlog,decisions,roadmap,vv_catalog}.md`, 7 figures,
`README.md`.
- [x] The remap's wall and image code moved to `bc::` (walls.hpp), shared;
      the remap's dumps unchanged
- [x] The velocity limiter's controls take the images across Symmetry
      walls, anywhere, on ranks; none at Piston walls
- [x] Tests: the limiter on an octant against the full cube (also turned and
      shifted walls), Sedov on an octant against the full cube at both
      orders (bound 1e-10), the octant at order 2 on 1, 2 and 4 ranks;
      Sedov 30's order-2 pins re-measured; two limiter cases moved off
      symmetry walls. ctest: serial 237/237, MPI 242/242; in the main build
      236/237 before the pins' update, then the 11 changed cases pass
- [x] No Symmetry wall, or order 1, or unlimited: bit-identical
- [x] Full re-validation: the convergence gate passes; the AMR gate failed
      on Sedov-AMR (1.541x the old uniform 120, bound 1.2x). Stopped and
      reported, as the task says
- [x] Cause: the origin cell alone; the old error partly cancelled order 2's
      overshoot (`NOTES.md`)
- [x] Decided by Luca (2027-01-01): kept; `SEDOV_UNIFORM_120_L1` 1.930e-2 to
      3.050e-2, the AMR gate then passes (Sedov-AMR 0.975x)
- [x] Sedov on the cube (not gated): order 2's L1 19% and 9% higher at 20 and
      40, above order 1's at 20, level at 40; 80 and Euler not re-run
- [x] Decided by Luca (2027-01-01), the cube's result known: the reference
      hashes of the 11 order-2 SP-V decks that changed are rewritten (hashes
      and steps only; order 1 and Taylor-Green were identical); order 2's
      start of a point blast is its own task (49e)

## Task 49c — The jet at the shell's junction at order 2 — ✅ DONE (no defect; gate item 2's entropy condition changed by Luca)

Files: `docs/{NOTES,backlog,decisions,roadmap,vv_catalog}.md`, `README.md`;
`scripts/kidder_shell.py` (the gate). No solver change (diagnostic patches in `build/kidder_shell/diag/`).
- [x] Step 1: the outer face is unstable in the exact flow, growth cosh(sqrt(l)
      s); order 2 matches it (l = 4, 8 within 2%, 16 within 8%), order 1 damps
- [x] Step 2: the velocity gradient is wrong by O(1) at the pressure faces, but
      a linearly exact one leaves the jet as it is: not the cause
- [x] Cause: the truncation error, at the junction against its surroundings;
      subtracted everywhere, no jet (4.3e-2 to 1.9e-5)
- [x] The jet grows with resolution: the seed falls as h, the gain doubles from
      10 to 20
- [x] 40 not re-run: Task 49's dumps used for it
- [x] Decided by Luca (2027-01-02), the results known: item 2's entropy bound
      is gated at least 10 degrees from the junction (94% of the mass), 0.0058
      at 20 and 0.0051 at 40; the maximum over all cells and the jet reported
- [x] `kidder_shell.py` gates it so and passes on Task 49's dumps; the current
      code gives the same values at 10 and 20 (40 not re-run)

## Task 49e — Why order 2 overshoots on a point blast — ✅ DONE (no defect found; no solver change)

Files: `docs/{NOTES,backlog,decisions,vv_catalog}.md`. Diagnostic patches
and scripts in `build/sedov_blast/diag/` (git-ignored).
- [x] Step 1: the radius error split by the virial identity; K / E is below
      the exact one at both orders, so the energy split does not cause it
- [x] Step 2: only V's reconstruction behind the shock separates the orders;
      the predictor-corrector, dt, the near-rest rule and the entropy limiter do
      not. Every switch that lowers the overshoot there adds order 1's damping
- [x] Cause: the O(h) offset of a captured shock in a decaying blast, 0.2-0.4 h
      at t = 1. An independent von Neumann-Richtmyer scheme has ~1 h, following
      its shock's thickness. Order 1's damping cancels most of it in 2D
- [x] Step 3: the 20^3 cube has the same offset, at both orders alike
- [x] Step 4: no root fix to make, so no re-validation
- [x] Left open, answered by Task 49f: why order 2's L1 is above order 1's on the cube at
      20, which the radius does not explain

## Task 49f — Why order 2's L1 is above order 1's on the Sedov cube at 20 — ✅ DONE (no defect found; no solver change)

Files: `docs/{NOTES,backlog,vv_catalog}.md`. Scripts, diagnostic build and
dumps in `build/sedov_cube49f/` (git-ignored).
- [x] Step 1: the excess is at the shock, ahead of it and just behind;
      order 1 at 40 re-run, its L1 as published (1.016e-1)
- [x] Step 2: even in direction at 20, so not Task 49b's dent. Order 2's front
      is 0.8% out, order 1's 0.3%; against the exact profile moved by that,
      order 2 has 0.088 and order 1 0.136. The mirror images move the front
      and leave the profile as it is
- [x] Step 3: the same on the eighth sphere at 20 and 40 (kept dumps); at 40
      the dent adds to it
- [x] Step 4: no root fix to make, so no re-validation
