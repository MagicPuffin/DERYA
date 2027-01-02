# Locked Technical Decisions

Read this before starting any task — these are settled, not open for
re-litigation mid-task. If a task seems to require violating one of these,
stop and report rather than deciding to override it.

## Architecture
- **Language/build:** C++17, CMake with `FetchContent` (no vendored deps, no
  system-package assumptions beyond the compiler/CMake itself).
- **AMR library:** p4est — but NOT a dependency until v0.4. v0.1-v0.3 use a
  minimal hand-rolled structured mesh (`src/mesh/`).
- **Parallelism:** built against p4est/libsc's real parallel API from day one,
  compiled with `--enable-mpi=no` (a genuine libsc build mode, single-rank
  stub, not a hack) — so real parallelism is a build-flag flip later, not a
  rewrite. `sync_ghosts`/`global_reduce` will be the sole MPI-aware layer
  above the p4est wrapper, once p4est lands at v0.4.
  Scheduled (Luca, 2026-11-30): shared-memory speed (serial hot spots,
  OpenMP) in v0.3.5, on the hand-rolled mesh; real MPI in v0.4 with p4est,
  the flag flipped there. No MPI on the hand-rolled mesh: v0.4 replaces
  it, so that work would be thrown away (`roadmap.md`, "v0.3.5 and
  parallelism").
  *Done in Task 40:* `ENABLE_MPI=ON` (the `mpi` preset, `build-mpi/`)
  builds libsc and p4est with the system's MPI, and `src/sync/` is the
  only code above `src/forest/` that calls MPI: halo exchanges of ghost
  cells and external nodes, min/max and integer reductions, ordered
  gathers, collective failure. How a rank's mesh and every step keep one
  rank's arithmetic: "MPI ranks keep one rank's arithmetic" below.
- **Field layout:** Structure-of-Arrays, local-index-plus-ghost-flag
  addressing throughout (the ghost half is a no-op until v0.4, but the
  addressing scheme is designed in from the start). *Done in Task 40*
  (`mesh::Partition`): a rank's cells are a contiguous range of its local
  cells, the ghosts around it in global order, and each node carries
  internal and owned flags; one rank's mesh has no partition at all.
- **Module boundaries are enforced by the build system**, not convention —
  each `src/<module>/` is its own CMake target; a module linking against
  something it shouldn't is a build failure.
- **Mesh is 3D-native from Task 2 onward** — hexahedral cells, `(i,j,k)`
  indexing, `nz` defaults to 1 (since Task 32 the `Mesh` itself is
  polyhedral, CSR, and the structured generator one producer of it). There is no separate 2D mesh implementation.
  "2D" test setups (Sod, etc.) run as a thin extrusion (`nz=1`, later
  possibly `nz=2` for symmetry checks) with symmetry/periodic BCs on the two
  thin faces — this matches the reference paper's own approach exactly
  (Sec. 6.2: their "Sod test" runs on a `4×4×200` 3D slab, not a true 1D
  mesh; their AMR implementation is "purely 3D" throughout). Caught and
  corrected after the first mesh task was built genuinely 2D (quad cells,
  `(i,j)` indexing) — that version is being generalized before anything
  downstream (face-area vectors, the Lagrangian solver) depends on it.
- **Boundary conditions act on the nodal solver**, not via ghost cells or
  cell fields (EUCCLHYD, paper refs [29, 30]; the paper itself doesn't spell
  them out). Each domain side gets one type. Symmetry/wall = `V_p . n = 0`,
  enforced by a Lagrange-multiplier solve of Eq. 4 (handles edges and corners
  where 2-3 walls meet, e.g. thin-slab z faces + Sod end walls). Outflow =
  prescribed pressure `P*` = owner cell pressure, added to `B`. Eq. 4's
  `M_p`/`B` are assembled over all faces including boundary faces. `bc`
  depends on `mesh` only. Decided at the start of Task 3, replacing the
  backlog's placeholder `apply(mesh, fields)` interface. Piston = a wall
  moving with velocity `u_w`, `V_p . n = u_w . n` (Task 8): the nodal solver
  starts from a guess with that normal part and takes Newton steps tangent
  to the walls, so the wall solve itself is unchanged.
- **Prescribed pressure boundary, and the time the steps see** (Task 21,
  for Kidder). `BoundaryType::Pressure` is outflow with a given `P*`
  instead of the owner cell's `P_c`: a constant, or a law `P*(t)` (Kidder's
  Eqs. 3.13-3.14, `bc::kidder_pressure`, with the gas's gamma). It is not a
  wall. The nodal solver stays time-free: each stage calls
  `bc::at_time(bcs, t)` once, which replaces every law by its value, and
  `apply_pressure_bcs` throws `std::logic_error` on a law left unevaluated,
  so a stage that forgot its time cannot pass silently. `scheme_step` and
  `predictor_corrector_step` take `t^n` (an explicit argument, before
  `dt`); `lagrangian_step` takes evaluated boundaries. Stage times, from
  thesis Eq. 2.42 (PC is `U^(1) = U^n + dt F(t^n, U^n)`, `U^(n+1) = U^n +
  dt/2 [F(t^n, U^n) + F(t^(n+1), U^(1))]`): order 1 at `t^n`; order 2's
  predictor at `t^n`, its corrector stage at `t^n + dt`. The law is not
  integrated over the step: each stage's `P*` is a point value, as are its
  fluxes, so the corrector's mean is the trapezoidal rule in time.
- **Two-shock (Dukowicz) impedance in the nodal solver**, not the paper's
  acoustic `Z_c = rho_c a_c`: `Z_cfp = rho_c (a_c + Gamma_c |(V_p - V_c) . n_pf|)`
  per cell, face and node, with `Gamma = (gamma+1)/2` for an ideal gas (from
  `EOS::shock_coefficient`). The acoustic Z vanishes in a cold gas (Noh,
  Saltzman) and makes `M_p` singular. A floor `Z >= rho a_min` was rejected:
  it has units, and since Z is the scheme's only dissipation, a small floor
  under-heats strong shocks while a large one turns into a tuned artificial
  viscosity. The two-shock Z tends to the Rankine-Hugoniot shock impedance
  `rho D` for strong shocks and needs no parameters. Conservation and
  entropy production hold for any `Z >= 0`.
  Since `Z_cfp` depends only on its own node's `V_p`, Eq. 4 becomes a
  per-node nonlinear system `sum S [rho (a + Gamma|s|) s - P] n = 0`
  (`s = (V_p - V_c) . n`), the gradient of a convex function. It is solved by
  Newton's method, Jacobian `sum S rho (a + 2 Gamma|s|) n x n`, starting from
  the mean of the surrounding cell velocities. Plain fixed-point iteration
  on Z was rejected: in the cold limit its slope at the solution is
  `-(1+r)^2/4` for a density ratio `r^2`, so it does not converge. Where every
  surrounding cell is cold and has the same velocity, `M_p` is singular. The
  forces there do not depend on `V_p`, and the Newton step uses a
  `1e-8 tr(J)` regularization, so V_p keeps its initial value. The corner
  forces use Z evaluated at the converged `V_p`; conservation is then exact
  up to the Newton residual. A cold, moving gas also needs
  `eps = E - |V|^2/2` clamped to 0 when it is negative by round-off (it
  throws beyond 1e-13 of the kinetic energy). Decided before Task 5 (Task 4b).
  Widened in Task 15 to 1e-13 of the larger of the cell's kinetic energy
  and the mesh's largest |E_c|: a cold cell at rest ahead of a shock gets
  its E_c as a sum of energy fluxes of the shocked flow's size, so it holds
  round-off of that size (Saltzman at second order: eps = -2.1e-14 with no
  kinetic energy, which used to throw).
  A Jacobian whose trace is below `DBL_MIN / 1e-8` also counts as singular,
  because its regularization would underflow (subnormal precursors ahead of
  the Saltzman shock gave 0/0; Task 8).
- **Lagrangian timestep** (the paper gives none; EUCCLHYD practice, after
  Maire et al.): `dt^{n+1} = min(C_cfl min_c lambda_c / a_c,
  C_V min_c V_c / |dV_c/dt|, C_M dt^n, dt_max)`, with `lambda_c = V_c /
  (largest face area)` (the shortest edge of a box cell) and `dV_c/dt =
  sum_p n_cp . V_p` (exact by the GCL) from the step just taken. Defaults
  `C_cfl = 0.25`, `C_V = 0.1`, `C_M = 1.01`, `dt_max = inf`. The volume
  criterion is what bounds dt in a cold gas (a = 0); a cold cell in
  uniform motion has no limit. The first step has no V_p, so the volume
  criterion is skipped and `dt^0 = min(dt_initial, CFL)`. The global min goes
  through `sync::global_reduce` (a no-op until v0.4). `lambda_c` uses every
  direction, so a thin-slab cell thinner than its in-plane size limits dt
  more than needed; slab tests keep the extrusion at least one cell wide.
  Decided at the start of Task 5.

- **Second-order extension (v0.2)**, decided in Task 9. The paper (Sec. 2.3)
  gives the Green-formula gradients (Eq. 6), SP-V (Eq. 7) and
  Barth-Jespersen (Eq. 8) and defers the rest to Georges' thesis [30]
  (HAL tel-01376682, kept locally as `docs/GEORGES_GABRIEL_2016.pdf`, not
  committed; Chapter 2 is in English). From the thesis unless marked "our
  choice":
  - *Reconstruction* (thesis Eq. 2.1): pressure and velocity only,
    `P~_c(x) = P_c + (grad P)_c . (x - x_c)`, `V~_c(x) = V_c + (grad V)_c
    (x - x_c)`, evaluated at the cell's nodes. `rho_c`, `a_c` (so the
    impedance's cell part) stay cell values.
  - *x_c = node average* (thesis Eq. 2.3), not the volume centroid. The
    reconstruction is then not conservative, which does not matter: the
    nodal solver guarantees momentum and energy conservation for any
    corner values.
  - *Gradients* (paper Eq. 6, thesis Eqs. 2.14-2.15) use the nodal values
    `P_cfp`, `V_p` of a *first-order* nodal solve at the same state ("these
    gradients depend on the first order solver"). Our choice where the
    thesis is silent: that solve is done afresh at each stage, not lagged
    from the previous step, so each stage costs two nodal solves. Lagging
    is a possible later optimization, to be measured against this.
  - *Second-order nodal solve* (thesis Eqs. 2.43-2.44): `P_c`, `V_c`
    replaced per corner by `P~_c(x_p)`, `V~_c(x_p)` in `B`, in Eq. 3 and in
    the corner forces. Our choice: the two-shock impedance's velocity jump
    is `s = (V_p - V~_c(x_p)) . n_pf` too (the thesis has the acoustic Z).
    Our choice (Task 12): outflow boundaries keep the owner cell's `P_c` as
    their prescribed pressure `P*`, not `P~_c(x_p)`; the boundary face then
    sees the reconstruction's jump `P~_c(x_p) - P_c`. Irrelevant where the
    state near the boundary is uniform (Sod); revisit if an outflow
    boundary misbehaves at second order.
  - *Limiter: SP-V* as in the paper (Eqs. 7-8): Barth-Jespersen with
    controls on the cells sharing a node with c (`C(P(c))`, c included; at
    Symmetry walls their mirror images too, *Mirror images* below, no
    other ghost cells: our choice) and extrapolated values at c's own nodes; velocity limited as a whole by one factor, from its
    projection on `V_c/|V_c|`. Our choice for `V_c = 0`: project on the
    pressure-gradient direction, else `e_x` (the thesis SP rule). Changed
    in Task 13 from "exactly 0" to "`|V_c|` <= 1e-8 of the largest `|V_c'|`
    over `C(P(c))`": at rest ahead of a wave, mirror cells of a 1D flow
    hold V_c = 0 in one and a 1e-17 round-off vector in the other, which
    projects on an arbitrary direction. On Sod at second order the factors
    then differed by up to 1 between mirror cells and the columns drifted
    1e-4 apart (v_y 2e-4); 1e-12 left 2e-9, 1e-8 leaves round-off. The
    pressure-gradient fallback has the same exact-zero test; no run has
    needed a tolerance there yet.
    Changed again in Task 22b, **to 1e-2** (`|V_c| <= 1e-2 max |V_c'|`).
    On cylindrical Sedov a cold cell ahead of the shock carries a
    precursor velocity ~2e-7 of its neighbours', pointing across the
    incoming radial gradient; projected on it, that gradient is not
    limited, and order 2 failed (negative eps at step 85 at n = 30;
    `vv_catalog.md`, "Sedov"). A V_c that small is whatever reached the
    cell first, not the flow being limited, so the threshold separates
    "at rest" from "moving with the flow", not round-off from signal. How
    it was picked (Sedov at 30, order 2, the same build with the threshold
    read at run time): 1e-8 and 1e-6 fail; every value from 1e-5 to 3e-1
    runs to t = 1 with the same L1 (1.0429e-1, 1.0432e-1 at 3e-1; cell
    densities within 4e-4 of the 1e-2 run's; against v0.3's first Sedov
    oracle, 5.5% low here, Task 46b: one oracle for every threshold, so
    the band stands). Near-rest cells at a wave
    front already move along the pressure gradient, so the fallback barely
    changes them: the result is flat over four decades, and 1e-2 sits
    inside that band, not at its edge. Effect on the order-2 dumps (Task
    22b): Noh and Taylor-Green (SP-V) byte-identical, Sod and LeBlanc
    layer 225 at round-off (1.6e-15 and 3e-13 in density; Sod's mirror
    columns still 1e-14 apart), Saltzman changed in the shock cells only
    (x in [0.60, 0.83], density up to 1e-2 mid-jump, 1122 steps instead of
    1121): the shock enters cold gas (P = 0) on the skewed mesh, where a
    cell's first velocity is below 1e-2 of its neighbours' and not along
    the pressure gradient. Its L1 moves by 0.16% at most (order 2:
    7.041e-2, 3.104e-2, 1.557e-2 at 50/100/200, from 7.030e-2, 3.102e-2,
    1.559e-2); the v0.2 gate still passes.
    Rejected: the direction from the pressure gradient whenever |V_c| is
    small against the velocity jump across the cell (|grad V| h): a
    second, mesh-dependent scale for the same idea, and it would switch
    in smooth flows (Taylor-Green's stagnation corners) where V_c's
    direction is meaningful.
    *Mirror images* (Task 49d, found in Task 49b; kept by Luca
    2027-01-01): the velocity controls also take, across each set S of
    Symmetry walls holding a node shared by c and c', the mirror image of
    V_c' for each c' of C(P(c)), c included (`bc::image_sets`, the rule of
    the remap's stencils, shared with it in `src/bc/walls.hpp`). A
    symmetric part of a domain is then limited as the whole: Sedov on an
    octant equals the full cube to round-off, 2.4e-2 apart in density
    without them. A mirrored pressure is the same number and an image has
    its cell's speed, so P and the near-rest test need none. Piston walls
    get none: no symmetric domain lies behind them. It is kept for
    consistency, not accuracy: Noh gains 31%, but Sedov 120's L1 goes from
    1.930e-2 to 3.050e-2. Sedov's change comes from the one cell at the
    origin (all of it at 30, where it was tested), which had chi ~0 while the blast started; that delay
    partly cancelled order 2's own overshoot of the shock radius
    (`NOTES.md`, "Task 49d"), which is the O(h) offset of a captured shock
    (Task 49e). Numbers in this file measured before Task
    49d are without the images.
    *Boundary values* (Task 23b, option (a) of Task 23, decided by Luca
    2026-11-30): the controls of a cell with a face on a **Pressure**
    boundary also include that face's first-order nodal values, the ones
    `cell_gradients` sums: `P_cfp` on the face for P, `V_p . u_c` at its
    nodes for V (`pressure_limiters`/`velocity_limiters` with nodal values
    and the `BoundarySet`). The near-rest test still uses the cells only.
    Without them a cell on Kidder's curved pressure boundaries is the
    extremum of its ghost-free neighbourhood and gets chi = 0. First tried
    on every boundary type, as planned; narrowed to Pressure boundaries
    because the slab's z walls then make every cell of a 2D run a boundary
    cell (all its own nodal V_p become controls, a looser limiter
    everywhere), and Sedov at 60 got worse at order 2 (L1 5.62e-2 from
    4.842e-2, though the shock moved to 0.9957 from 0.991; Sedov's L1 here
    against v0.3's first oracle, Task 46b). On the other
    runs that version was better or level (Noh 200 L1 4.61e-3 from 7.91e-3,
    Sedov 30 7.68e-2 from 1.043e-1, Sod 200 level), and Kidder was the same
    as with Pressure only, so nothing was lost. Outflow is left out too:
    no run measures it yet (Guderley, Task 24, does not either: its
    outflow at r = 3 is too far out to reach the compared window). Only
    Kidder has a Pressure
    boundary, so every other dump is byte-identical to Task 23's (checked:
    Sod, Noh, LeBlanc layer 225, Sedov 30 at order 2). Kidder's inner
    ring stays limited (chi_V ~0.12): the first-order V_p there has
    V_p . n = V_c . n + (P_c - P*) / Z, faster inward than V_c, while the
    exact |V| is smallest at the inner face, so the boundary control lies
    on the wrong side of V_c and adds no room. Its entropy (0.032 at 40)
    failed the gate; the MM limiter (Task 23c, below) did not fix it.
    *The previous step's V_p* (Task 23d, decided by Luca 2026-12-02 from
    Task 23c's check): at the nodes of a Pressure face the velocity
    controls are the first-order V_p **and** the previous step's mean V_p
    (what `predictor_corrector_step` returns, the step's node motion; both
    stages of a step take the same one; none on the first step, which
    keeps the first-order one alone). The pressure controls are unchanged.
    Measured at 10/20/40, order 2, three variants: the previous V_p
    *instead of* the first-order one on the inner face only (Task 23c's
    probe) gives entropy 0.0195, 0.0100, 0.0050; instead of it on *every*
    Pressure face, 0.052, 0.025, **0.0124** (fails: at the outer face the
    first-order V_p has the right sign and the previous one is the
    tighter control); **both** on every Pressure face, the same numbers as
    the inner-face probe to every printed digit (L1 2.315e-4 at 40, rings
    symmetric to 2e-11): at each face the looser control binds, the
    previous V_p at the inner face, the first-order one at the outer. So
    both, on every Pressure face: no face singled out, and a control is
    only ever added. The lagged velocity is the driver's `node_velocity`
    (it already kept it for the timestep's volume criterion), passed
    through `scheme_step`; not in the dump, since there is no restart yet
    (v1.0's restart schema must carry it, or a restarted run differs from
    an uninterrupted one in the pressure-boundary cells). Every other run
    has no Pressure boundary, so its dumps are byte-identical (checked:
    Sod 200, Noh 200, Sedov 30 at order 2). Kidder's gate now passes
    (`vv_catalog.md`, "Kidder").
  - *Limiter: MM* (Task 23c, thesis Sec. 2.4, Eqs. 2.32-2.39), a third
    `Limiter` value (`"mm"`) next to SP-V, not replacing it: the thesis
    builds it for 1D and radial flows and does not run it on Taylor-Green.
    It replaces the cell gradients: nodal gradients by the Green formula
    on each node's dual cell, projected on xi_c = (grad P)_c / |.| (the
    cell's Green gradient; e_r = x_c / |x_c| where that is zero, as the
    thesis, e_x at the origin), and minmod over the cell's nodes:
    (grad P)_c = m_P xi_c, (grad V)_c = m_V xi_c (x) xi_c; chi = 1.
    Our choices where the thesis is open: the dual cell's boundary part
    takes the first-order nodal values (P_cfp, V_p) on *every* boundary
    face, walls included (the thesis: "it is possible to replace the
    values in the ghost cell by the nodal fluxes"); the dual volume v_p is
    the sum of the corner volumes (x_p - x_c) . n_cp / 3 (they partition
    V_c and are V_c / 8 on a parallelepiped) instead of the thesis's
    tetrahedra of Eq. 2.35. The formula is then exact for linear fields
    at interior nodes; on the boundary the nodal values sit at x_p, so it
    is exact only along directions the node's cells balance (on a
    one-cell slab: in-plane, except at the corners of the rectangle, where
    it is exact along the axes only). The zero test on (grad P)_c is exact,
    as the thesis's. Not adopted for the gate: on Kidder it is worse than
    SP-V (`vv_catalog.md`, "Kidder"), because (grad V)_c keeps only its
    xi xi part. Kidder's V = (h'/h) r has gradient (h'/h) I, so MM drops
    the hoop strain in every cell and makes entropy everywhere at rate ~1
    (0.012 mid-shell at 40). Every SP-V dump is byte-identical (checked:
    Kidder 10, Sod 200, Noh 100 at order 2). On Guderley (Task 24), the
    radial shocked flow it was built for, it is worse than SP-V and than
    order 1 at t = 0.6 (L1 7.9e-2 at 100, SP-V 5.0e-2, order 1 5.2e-2) and
    breaks the rings' symmetry; by Luca's 2026-12-02 rule it was removed
    in Task 24b (the code, its tests, `"mm"` in decks and `convergence.py
    --limiter mm`; every SP-V, unlimited and order-1 dump byte-identical).
    This entry and `vv_catalog.md` keep what it measured; the code is at
    commit d02a4ab (Task 23c).
  - *Entropy limiter* (Task 39b, adopted by Luca on 2026-12-23 after the
    trace in `NOTES.md`, "After Task 39"; **the criterion is ours**, not the
    paper's or the thesis's). After a stage's second-order nodal solve, each
    cell's internal-energy rate splits into a pdV power and an entropy
    production (`cell_energy_rate`): m_c d(eps_c)/dt = W_c + D_c, with
    W_c = -sum_e P~_g (V_p - V_c) . S_e n_e and
    D_c = -sum_e Z_e ((V~_g - V_p) . n_e) ((V_p - V_c) . S_e n_e). Every
    cell with D_c < -|W_c| gets chi_c(V) = 0 (its corner velocities become
    V_c; its pressure reconstruction is kept), and the nodal solve and the
    impedances are redone, until no cell is added (`limit_entropy`). A cell
    so limited has D_c = sum_e Z_e S_e ((V_p - V_c) . n_e)^2 >= 0 whatever
    its nodes do, as at first order: that is the guarantee. Every other
    cell ends with D_c >= -|W_c|. Cost: one pass over the face corners per
    stage, plus a nodal solve per pass where it fires. Where it does not
    fire nothing changes, bit for bit.
    - *Why D_c < -|W_c|:* D_c < 0 alone is common and harmless at second
      order (0.2-67% of cell-stages in the screen of `NOTES.md`). D_c <
      -|W_c| picks out the pathology: a cell that loses internal energy
      while compressed (W_c > 0), or cools at more than twice its pdV rate
      while expanding (W_c < 0). In cold gas the corner pressures are 0, so
      W_c = 0 and the test is D_c < 0: a cell with no internal energy may
      lose none.
    - *SP-V only (our choice):* with `"limiter": "none"` it does not act.
      That is the unlimited scheme of the smooth convergence test, and
      there the criterion would act: Taylor-Green is nearly
      divergence-free, W_c ~ 0, so the test becomes D_c < 0. Measured with
      it on: 5316 cell-stages at 40 x 40 (none at 10 and 20), 107916 at 80;
      the 40's gated numbers change (L1 8.083e-3 to 7.911e-3, Linf 2.141e-2
      to 2.290e-2). On Taylor-Green with SP-V (not gated) it fires 3908
      times at 40, L1 9.935e-3 to 9.901e-3.
    - *Where it fires* (Task 39b's re-validation, `NOTES.md`):
      Woodward-Colella, the case it is for, at the blast waves' collision
      (12 cell-stages on the uniform 125 in Euler mode, 192 on each
      Euler-AMR run, 1-96 in Lagrange mode); at order 2 on Saltzman 100
      and 200 (186, 2466, in the cold gas the shock runs into), Guderley
      (6-94) and Sedov (3-8). Never on Sod, Noh, Kidder or LeBlanc. No run
      redoes a step any more. Every gated number holds to its printed
      digits, except Woodward-Colella Euler-AMR's ratio (0.395x to
      0.396x), the run it is for. Cost where it does not fire: 1.3-1.8% of
      CPU at order 2.
    - *Accepted by Luca (2026-12-23)* with the task as delivered:
      Woodward-Colella's L1 up to 0.2% larger, for a scheme that no longer
      needs the retry there.
  - *Limiter: SP-V split* (Tasks 40c and 43, `"sp-v-split"`; **our
    choice**, not the paper's: its Eq. 7 scales the whole velocity
    gradient by one factor; **removed in Task 43**). One factor per part
    of the velocity gradient, each scaling only what its own controls
    bound, with u = u_c the direction SP-V projects on (V_c / |V_c|, or
    its near-rest fallbacks):
    `V~_c(x_p) = V_c + chi_along u u^T (grad V)_c (x_p - x_c) +
    chi_across (I - u u^T)(grad V)_c (x_p - x_c)`.
    chi_along is SP-V's chi_c(V), unchanged (its controls, its
    pressure-boundary values, its near-rest rule). The entropy limiter set
    the corner velocities to V_c, so both factors to 0.
    - *Why:* the projected controls of Eq. 7 bound only the part along u.
      At a cell that is the fastest of its stencil Barth-Jespersen gives
      (hi - ref) / (projected jump), hi the fastest of its own z column,
      so chi_c(V) is the column's round-off over the jump (0 in one layer,
      1e-12 in the next), and Eq. 7 scales the part across u, the hoop
      strain of a radial flow, by it. Each stage hands the column's
      round-off back multiplied by |(I - u u^T) G h| over the projected
      jump: Sedov's slab parted its z layers (`NOTES.md`, "Task 40b",
      "Task 40c"). Split, a corner value moves by round-off when its
      inputs do. Both bounds below are rotation-invariant as SP-V is, with
      no threshold and no new parameter (a threshold, counting a range
      within 1e-12 as none, kept the slab but left the sensitivity
      wherever chi binds on a small jump; Task 40b).
    - *Task 40c's chi_across, a disk:* Barth-Jespersen on the length of
      the part across u, one factor per cell: the largest in [0, 1]
      keeping |(I - u u^T)(grad V)_c (x_p - x_c)| at c's nodes within the
      largest |V' - (V' . u) u| over the same controls V' as chi_along.
      Measured: the slab at round-off, but gated numbers worse (Saltzman
      5.6-6.6%, Sedov 120 25%, Guderley at 0.6 0.5-3.6%, Sedov-AMR 0.973x
      to 1.196x of its bound's 1.2x; `vv_catalog.md`, "SP-V's split"), the
      task's stop condition. (Sedov's against v0.3's first oracle; against
      Task 46b's, from the same dumps, Sedov 120 17% and Sedov-AMR 0.988x
      to 1.128x: still beyond the stop condition.) It bounds the length,
      not the direction, so where u is not the flow's direction (near
      rest, or just set moving, at the foot of a shock into gas at rest)
      the part across u went nearly unlimited where chi_V cut it
      (`NOTES.md`, "Task 40c").
    - *Task 43's, per corner along its own direction:* at each corner, w =
      (I - u u^T)(grad V)_c (x_p - x_c) and e = w / |w|, the largest
      factor in [0, 1] keeping the value along e within the controls', at
      most max (V' - V_c) . e over the cells of C(P(c)), the node
      velocities of c's Pressure faces (as chi_along) and the mirror
      images V' - 2 (V' . n) n across each Symmetry face of c of the cells
      of C(P(c)) with a node on it; 1 where w = 0; chi_c(V) at every
      corner where u is a near-rest fallback (Eq. 7 there). Each part
      fixed what the screen showed (`NOTES.md`, "Task 43"): the least over
      the corners parted the slab (round-off over round-off where the
      hoop strain is zero), splitting near rest made the entropy limiter
      fire ahead of shocks (1195 cell-stages on Saltzman 50), no mirrors
      cut the hoop strain at Kidder's sector walls (entropy 0.18 at 20),
      a cell's own mirror only parted Guderley's rays.
    - *Measured (Task 43): removed, Eq. 7 stays.* The go/no-go (Luca,
      2026-12-28, a bounded trade): every gate bound, the slab, no
      threshold, every reference dump unchanged, and no gated L1 more than
      5% above SP-V's. The slabs held at round-off and `convergence.py`'s
      gate passed, Saltzman 10-22% and Sedov 30 and 60 47% and 18% below
      SP-V; but Sedov 120 was 39% above (2.630e-2 against 1.896e-2, its
      rate from 60 0.60 against 1.35), at and behind the shock at every
      angle (mass ahead of r = 1), not at the walls, and Sedov-AMR in
      Lagrange mode over its gate bound (1.324x of uniform 120's L1, bound
      1.2x; SP-V 0.973x). (Sedov's against v0.3's first oracle; against
      Task 46b's, from the same dumps, Sedov 120 29.5% above, 2.500e-2
      against 1.930e-2, and Sedov-AMR 1.224x, SP-V 0.988x: still over. The
      split's cells just inside r = 1 are denser than SP-V's, so its L1
      fell with the oracle where SP-V's rose.) So the split was removed as
      Task 24b removed MM: the code, its tests and `"sp-v-split"`
      (`parse_deck` rejects it), every SP-V dump byte-identical. Item 6 on
      Sedov stays reported (Task
      40b, decision 1(b)). This entry, `vv_catalog.md` and `NOTES.md` keep
      what both measured; Task 40c's code is at commit f68e467.
  - *Time integration: predictor-corrector* (thesis Sec. 2.6.1, Eqs.
    2.42-2.49, alpha = 1): an Euler predictor to state (1), then the
    corrector averages the predictor's and its own fluxes and nodal
    velocities. Each stage = first-order solve, gradients, SP-V,
    second-order solve, so ~4 nodal solves per step (~4x the first-order
    cost; measured ~4.5x on Sod and Noh). dt is computed once per step,
    before the predictor (the thesis computes it inside the predictor,
    after the nodal solve); the step hands the timestep controller the
    mean nodal velocity the mesh moved with. The thesis's
    GRP alternative (Sec. 2.6.2) is cheaper and less dissipative but needs
    time derivatives of the nodal velocities and face vectors; deferred
    until cost matters.
  - *Timestep:* the existing controller unchanged. The thesis (Sec. 1.5)
    also has an internal-energy positivity criterion; added only if a
    second-order run needs it.
  - *Smooth convergence problem:* the Taylor-Green vortex (thesis Sec. 3.2,
    after Dobrev et al.): stationary, smooth, exact, and the thesis's Table
    3.1(b) gives reference errors for this exact scheme (PC, Green
    gradients, unlimited: L1 order 1.98 at 320x320). It needs a prescribed
    energy source term (thesis Eq. 3.6, Appendix B). Rejected: a 1D simple
    wave (needs a characteristics solver for the oracle and has no
    reference numbers); Kidder (stays in v0.3).
    Settled in Task 14, our choices where the thesis is silent: the source
    adds `V_c S(x_c)` (x_c the node average, the cell's current volume and
    position) to `m_c dE_c/dt`, at each predictor-corrector stage like the
    fluxes (the predictor's at s^n, the corrector the mean of s^n's and
    s^(1)'s; Appendix B only adapts the GRP step); at first order it is
    forward Euler at t^n. The initial state and the exact pressure are
    point values at each cell's node average, the exact one at the cell's
    *current* position (the profile is stationary in the Eulerian sense,
    the cells move). Domain [0,1]^3, one cell in z, as the thesis. Eq. 3.5
    is `rho0 C1^2 / 4 (cos 2 pi x + cos 2 pi y) + C2`, so (1, 1, 1) gives
    P in [0.5, 1.5]; a deck must keep C2 > rho0 C1^2 / 2. Table 3.1(b)'s
    20x20 E_L1 "2.11e-3" is a typo for 2.11e-2 (its order, 0.82, needs it).
    Our errors are within 25% of the thesis's at every mesh to 160x160,
    and the orders match (L1 1.95 vs 1.94 at 160x160).
  - *Known risk:* the thesis reports its SP limiter failing on Noh and
    Sedov (non-monotone, oscillating), where only its MM limiter (Sec. 2.4)
    works. The paper's SP-V reportedly fixes this. If Noh at second order
    oscillates, the MM limiter is the fallback, decided then. Checked in
    Task 15: planar Noh at second order with SP-V does not oscillate (the
    peak rho 4.81 is the wall-heating start-up error, 2nd-3rd cell from the
    wall), so no MM limiter for now; Sedov (v0.3) is the next check.

- **v0.3 test problems**, decided in Task 16. All four run as the
  *cylindrical* (or planar) problem on a thin slab, one cell in z, with
  symmetry walls on z; spherical and 3D runs are v0.5. The paper's own
  Sedov (Sec. 6.4) is spherical on an eighth-sphere AMR mesh, so it is a
  v0.4/v0.5 parity check, not v0.3. Constants below were checked against
  ExactPack (`.venv`) or derived here where marked.
  - *LeBlanc* (planar shock tube): gamma = 5/3, (rho, eps) = (1, 0.1) for
    x < 3 and (1e-3, 1e-7) beyond, so P = 2/3 x 1e-1 and 2/3 x 1e-10,
    x in [0, 9], t = 6, at rest, walls at both ends (no wave reaches them
    by t = 6). The Riemann solution, from ExactPack's `IGEOS_Solver` and
    from `convergence.py`'s `sod_exact` with these states (they agree to
    1e-11): p* = 5.156e-4, u* = 0.6218, rarefaction head at x = 3 - 6 a_L
    = 1 (a_L = 1/3), contact at x = 6.731, shock at x = 7.975 with
    rho = 4e-3 (the strong-shock limit (gamma+1)/(gamma-1) x 1e-3, to 5e-7)
    and eps = 0.1933 behind it. Solved in place like Sod in
    `convergence.py`; Task 19 also wrote an oracle file
    (`tests/oracle_data/leblanc.json`, ExactPack, every 0.005 with the two
    jumps) for the ctest and the profile plots, and the two agree to
    1.1e-11. Mesh n x 1 x 1, cubic cells.
    *Gated setup changed* (Task 19b, agreed with Luca 2026-11-26): the
    uniform mesh leaves the shock 0.3-0.4 ahead at 900 cells from
    start-up entropy in the few heavy cells at the contact (`vv_catalog.md`,
    "Why the shock is ahead"), so the gate runs on meshes with [2.96, 3]
    refined x64 (Task 19c; [2.95, 3] does not fit the 225 mesh); the
    uniform family stays, reported.
  - *Sedov* (cylindrical): Cartesian quarter plane [0, 1.2]^2, one cell in
    z, symmetry walls on all sides (Maire et al.'s 2D setup and the
    thesis's cube cut to 2D), gamma = 1.4, rho = 1, P = 1e-6, at rest; the
    blast energy goes into the one cell touching the origin as internal
    energy. ExactPack's `CylindricalSedov` default E0 = 0.311357 is per
    unit length *for the full plane* and puts the shock at r = 0.75 at
    t = 1, not 1 (its docstring; checked). For r = 1 at t = 1 the full
    plane needs E = alpha rho = 0.984074 (ExactPack's alpha for gamma =
    1.4), so the quarter plane gets **E = 0.246019 per unit length**. The
    literature's 0.244816 (Maire et al.) puts the shock at r = 0.9988.
    The deck gives the energy per unit length in z; the driver multiplies
    by the slab thickness, so the decks differ only in cell counts
    (`initial.energy_spike`, Task 22: the energy replaces the corner
    cell's background internal energy, split by mass if several cells
    share the point, so the total is E L_z plus the other cells'
    background, 0.246019 + 3.6e-6 per unit length). Final
    time t = 1, peak density 6 at the shock (the strong-shock limit).
    Polar mesh rejected for Sedov: it would need degenerate cells at the
    origin, where the energy goes, and the Cartesian mesh is the standard
    2D test of grid imprinting (the thesis's node crossing on the axes).
  - *Kidder* (cylindrical shell): quarter shell r in [0.9, 1], theta in
    [0, 90] degrees, polar mesh (Task 20), symmetry walls on the planes
    theta = 0 and 90, the exact pressure (Task 21) on the inner and outer
    surfaces: P_b(t) = P0(r_b) h(t)^(-2 gamma / (gamma - 1)) (thesis Eqs.
    3.13-3.14), with P0(0.9) = 1, P0(1) = 2^gamma. Initial state thesis
    Eq. 3.10 with rho_inn = 1, rho_out = 2, P = rho^gamma, at rest.
    *Derived here:* Kidder's homogeneous isentropic compression R = h(t) r
    in d dimensions needs h'' h^(d (gamma - 1) + 1) = const, and the
    thesis's h = sqrt(1 - (t / t_foc)^2) has h'' h^3 = -1 / t_foc^2, so
    **gamma = 1 + 2/d = 2 in 2D** (5/3 in 3D, the thesis's). Eq. 3.10 and
    Eq. 3.12 for t_foc hold for any d; density scales as h^-d and pressure
    as h^(-d gamma), which equals the boundary law's h^(-2 gamma/(gamma-1))
    only at that gamma. With gamma = 2: a_inn^2 = 2, a_out^2 = 4, t_foc =
    sqrt(0.19 / 4) = 0.217945 (Eq. 3.12 at gamma = 5/3 gives the thesis's
    0.254345, which checks the formula). Final time **tau_1 = (sqrt 3 / 2)
    t_foc = 0.188746**, h = 1/2, radii 0.45 and 0.5. tau_2 = 0.99 t_foc is
    reported if it runs, not gated. Not checked against Maire et al. 2007
    (the thesis's [93], not available here); the derivation is the check.
    Closed form evaluated in place, no oracle file.
    *Done in Task 23:* `initial.kidder` takes only the densities; the
    radii are the polar mesh's r range, so the profile and the mesh cannot
    disagree. The initial state is a point value at each centroid's
    radius, as Taylor-Green's (not a cell average). The boundary laws keep
    their own `p0` and `t_focus` (Task 21); the ctest checks the decks'
    values against the closed form. Slab thickness = the radial cell size,
    0.1/n. Found: SP-V cuts the cells on the curved pressure boundaries
    to first order (each is the extremum of its ghost-free neighbourhood),
    and the gate fails on the entropy (`vv_catalog.md`, "Kidder"). With
    the boundary values (Task 23b, "Limiter: SP-V" above) only the inner
    ring is still limited, and the gate still fails on its entropy. With
    the previous step's V_p among those controls (Task 23d) it passes.
  - *Guderley* (cylindrical): ExactPack's `Guderley(geometry=2)` covers it
    (Lazarus's Table 6.4, lambda = 1.197141 at gamma = 1.4). Its time is
    Caramana-Whalen's, t = 0.750024322 (t_L + 1): the converging shock is
    at r = 1 at t = 0 (rho = 6, u = -0.696, P = 0.581 just behind it) and
    reaches the axis at **t_c = 0.750024**, at r_s(t) = (1 - t /
    t_c)^(1/lambda) before that (0.2607 at t = 0.6). Ahead of it the gas
    is cold, rho = 1, at rest; behind it the inflow extends to infinity
    (rho 10.3, u -0.53 at r = 2). Setup: gamma = 1.4, start at t = 0 from
    the exact solution sampled at each cell's radius (a radial profile
    table from the oracle, `initial.radial_profile`, Task 24), **polar
    mesh r in [0, 2]**, theta in [0, 90], symmetry walls on the planes,
    outflow at r = 2. The outer boundary is not prescribed from the exact
    solution: that needs the boundary's particle path, and ExactPack's
    solver takes ~1 min per time level. Instead the domain is big enough:
    a disturbance from r = 2 moves in at u - c ~ -0.83, so by t = 0.9 it
    is near r = 1.25, outside the compared window **r <= 1**. Compared at
    **t = 0.6** (converging shock at 0.2607, before the collapse) and
    **t = 0.9** (after the reflection, rho ~ 58 near the axis), one run
    to t = 0.9 with an intermediate dump. The polar mesh down to r = 0 has
    degenerate cells on the axis (the x_min side collapses to a point, its
    faces have zero area), as in the classic polar-grid Noh. Today
    `wall_constraints` (`src/bc/bc.cpp`) normalizes each face normal with
    no zero check, so Task 20 must skip zero-area faces there and in the
    corner geometry, and test it. The axis node lies on both walls, so it
    is pinned, which is the symmetry the problem needs. If degenerate cells
    turn out not to work cleanly in Task 20, the fallback is a Cartesian
    quarter plane [0, 2]^2 (grid imprinting at the focus), decided there.
    *Done in Task 20, no fallback needed:* on the axis the structured
    nodes (0, j, k) are generated as **one node per level k**, so the i = 0
    cells are triangular prisms (corners 0 and 3, 4 and 7 the same node).
    Kept as separate nodes they would not be pinned (only the copies on the
    two planes see a wall) and their M_p would be singular along their ray
    (only the radial faces at theta_j touch them), so they would split.
    The merged node sees every radial face, and the walls on theta = 0 and
    90 plus z pin it (V_p = 0, it stays exactly at r = 0). The x_min faces
    there have exactly zero area: `wall_constraints` skips them (the only
    unchecked normalization; the nodal solver and impedances already
    skipped S = 0) and an outflow there adds zero force. A face can list
    the axis node twice, (a, a, q, r); `cell_face_vectors`' match by node
    id gives both corners the first entry, which is right because the two
    entries of a collapsed edge are equal ((a - r) x (q - a) / 8), checked
    by a test. A pressure blob on a 30x20 axis mesh runs 0.2 at both orders
    with no NaN and positive volumes (not a test, the setup is not round).
    cos and sin of theta are exact at multiples of 90 degrees and mirror
    images about 45 within a quadrant, so the planes are exact and the
    mesh is symmetric about the diagonal bit for bit when the nodes are.
    *Done in Task 24, with two corrections to the setup above:*
    (1) **Time units.** ExactPack's `Guderley` takes t in Caramana-Whalen
    time, t = 0.750024322 (t_L + 1), but returns u and P in Lazarus time
    t_L (`ramsey.state`; checked: u = -0.696 just behind the shock at t =
    0 is 2/(gamma + 1) of the shock speed dr/dt_L = -1/lambda = -0.835,
    while dr/dt = -1.114). A run started from its t = 0 profile would
    reach its t = 0.6 profile only at t = 0.79997. The oracle
    (`tests/oracle_data/guderley.json`) is rescaled to Caramana-Whalen
    time instead: u and the sound speed / 0.750024322, P and eps / its
    square, rho unchanged (rho 6, u -0.928, P 1.034 just behind the shock
    at t = 0). The run's clock is then t, and the times above (collapse at
    0.750024, r_s(0.6) = 0.2607, the gate's) hold as written. (2)
    **Domain r in [0, 3]**, not [0, 2]. The estimate above used
    ExactPack's Lazarus velocities: in the run's time a disturbance from r
    = 2 moves in at u - c ~ -1.1 to -1.2 and reaches r ~ 0.95 by t = 0.9.
    Measured at 50 cells on [0, 2], order 1: outer boundary at r = 2
    against r = 3, the density on r <= 1 differs by 3e-5 at t = 0.6 but up
    to 5e-3 near r = 0.9 at t = 0.9, and the L1 at 0.9 by 10% (0.2010
    against 0.1828); r = 3 against r = 4, 5e-11 at both times. The cell
    size is the decided one, dr = 2/n: 75/150/300 x 20/40/80 cells, the
    family still named 50/100/200 (cells on [0, 2]); slab thickness dr.
    The finest mesh run to t = 0.9 is 100 (Luca, 2026-12-12: 200 would
    take ~6 h and ~31 h of CPU); 200 is measured to t = 0.6 only.
    The initial state: `initial.radial_profile` names the oracle file,
    whose t = 0 profile (every 0.001 on [0, 3], the shock at r = 1 a jump)
    is sampled at each centroid's radius, rho, P and V = u (x, y) / r (as
    Kidder: a point value). The comparison profiles are the same file's t =
    0.6 and 0.9, every 0.001 (from r = 0.001 at 0.9, where r = 0 is the
    similarity variable's x = infinity and ExactPack's integration does not
    converge). One run per mesh and order to t = 0.9, dumping every 0.1
    up to 0.7 (`output.dumps`, a step cut to land on each: a dump is bit for
    bit the state of a run to its time) for the trajectory. No `dt_initial`
    is needed: the shocked gas bounds the first dt. Shock radius: per ray
    (cells i + n_r j of one j), where the density first exceeds 3.5 going
    out from the axis (halfway between the 1 ahead and the strong-shock 6
    behind), linear between centroid radii; the mean over the rays.
    Symmetry: the spread of density over a **ring** (fixed i), not over
    radial bins: the Lagrangian rings compress by up to 75 in density, so
    a bin of the initial cell width holds several rings across the shock
    (bins gave a "spread" of 4.9 at t = 0.6 on rings uniform to 1e-12).
    Found: the two rings that start next to the shock keep a density
    deficit (start-up error, as Noh's wall heating); after the reflection,
    at order 2 only, the axis prisms vary smoothly from the walls to the
    diagonal (8% in ring 0 at 50, 4e-5 of the compared volume), mirror
    symmetric to 2e-12 (`vv_catalog.md`, "Guderley").
  - *Meshes and walls:* Cartesian for LeBlanc and Sedov, polar for Kidder
    and Guderley. The polar mapping takes the structured box's x range as
    r and its y range as theta in **degrees** (0 and 90 are exact in a
    deck), nodes at (r cos theta, r sin theta, z); sides keep their tags
    (x_min inner surface, x_max outer, y_min the theta = 0 plane, y_max
    the other). A curved boundary is only ever a pressure boundary
    (outflow or prescribed P*), never a wall: `wall_normals` counts
    non-coplanar faces at a node as separate walls, so a curved wall would
    pin its nodes like an edge. Walls only on planes.
  - *Error metric:* L1 of density against the exact profile at each
    cell's radius, r of its node average (the dump's `centroid`, as
    v0.2), `sum_c |rho_c - rho(r_c, t)| V_c / L_z` (per unit length of
    slab; for LeBlanc per unit cross-section, as Sod). Kidder adds the
    inner and outer radii (mean radius of the nodes on x_min, x_max)
    against h(t) 0.9 and h(t), and the entropy max_c |P_c / rho_c^gamma
    - 1|. Symmetry, for the radial problems: per radial bin of one cell's
    width, the spread (max - min) of cell density over the cells in it;
    reported as the largest spread behind the shock, and plotted as the
    thesis's scatter plots.
  - *Oracles:* closed forms (LeBlanc's Riemann solution, Kidder) are
    evaluated where used, as Sod is today (LeBlanc also has an oracle
    file, as Sod does). Sedov and Guderley come from
    ExactPack via `scripts/gen_oracle_data.py` as fine-sampled radial
    profiles with their jumps in `tests/oracle_data/`, so neither ctest
    nor `convergence.py` needs ExactPack at run time (ExactPack's Guderley
    takes minutes per time level). Sedov's is sampled at ExactPack's own
    evaluation points (3001 on r in [0, 1.7]; Task 46b, as
    `sedov_sphere.json` in Task 46): ExactPack's Sedov evaluates on its
    grid and interpolates linearly to the points asked for, and the first
    file, asked every 0.001, had its sample at r = 1 interpolated across
    the shock (2.46 for ~6), so the Sedov L1 printed before Task 46b were
    0-5.5% low. The other oracles are evaluated at each sample:
    Guderley's by an ODE per point, Sod's and LeBlanc's by `IGEOS_Solver`,
    which adds the points asked for to its own grid, Noh's and Saltzman's
    in closed form (checked in Task 46b).
  - *Known risks*, to report, not tune: the thesis's SP limiter kept the
    node crossing on the axes and the bowtie hourglass at 45 degrees on
    Sedov where only its MM limiter cleared them (seen at first order too,
    in 3D; the thesis says 2D EUCCLHYD does not show them); Kidder's
    exponential growth of mesh defects near the outer surface, where the
    thesis's SP limiter gave inner-face oscillations at second order (a
    2D polar mesh is equi-angular, no triple point, so tau_1 should hold);
    LeBlanc's 1e9 pressure ratio and cold right state (the negative-eps
    tolerance, the Newton flux scale, SP-V near zero velocity) and its
    known eps overshoot at the contact. If SP-V fails on Sedov or Kidder,
    the MM limiter (thesis Sec. 2.4) becomes its own task; the gate is not
    loosened to pass.

- **Build trees:** `build/` is optimized with debug symbols
  (`RelWithDebInfo`, the default build type and the `default` preset) and is
  where tests run; `build-debug/` (`Debug`, the `debug` preset) is only for
  stepping through code; `build-mpi/` (the `mpi` preset, Task 40) is
  `build/` with MPI, for runs on several ranks, its own `_deps/`. The integration tests are ~12x slower unoptimized
  (Saltzman: 2.5 min vs 11 s). Results are bit-identical between the two,
  since neither uses `-ffast-math` or FMA contraction (no `-march`); keep it
  that way, or expect last-bit differences the test tolerances must absorb.
  Decided after Task 8.

- **Speedups keep every floating-point operation** (v0.3.5, Task 27). A
  change may compute a value once instead of many times, fuse loops, or
  pack two identical operations into one SIMD instruction, but never
  reassociate an expression, replace a division by a reciprocal, or change
  the order of a sum: the gate wants the dumps bit-identical to Task 26's
  reference. So the nodal solver keeps `Z * Sn[i] * Sn[j] / S` as written
  (precomputing Sn x Sn / S per solve, as Task 26 proposed, would round
  differently), and its M_p and J_p are accumulated as pairs in a GCC/Clang
  vector type (`__attribute__((vector_size(16)))`, SSE2, in the x86-64
  baseline), so that one `divpd` does both divisions, each lane doing what
  the scalar code did. That extension ties the build to GCC or Clang
  (MSVC lacks it); the scalar code before it (M_p, then J_p in a second
  pass) is the portable fallback, bit-identical and ~18% slower overall.
  GCC 13 at -O2 does not vectorize the scalar version by itself.
- **No heap allocation per node or per cell in a step** (v0.3.5, Task 28).
  A step allocates whole arrays, a few dozen of them, never a small block
  per node or cell: per-entity data of bounded size goes in fixed arrays
  (`bc::WallNormals`, at most three normals; `bc::WallBasis`), and
  variable-length data in one flat array with offsets
  (`NodeNeighborhoods`). Glibc carves such small blocks out of the freed
  per-stage arrays, the next array no longer fits in the gaps, and the
  heap grows at its top: Sedov at 320x320 reached 4.2 GB of RSS in 30
  steps for 330 MB of live data (before: ~5 million allocations per step,
  `wall_constraints`' and `node_neighborhoods`' `vector<vector<...>>`).
  A fixed `M_MMAP_THRESHOLD` (`mallopt`) also stops the growth, but at
  glibc's 128 KiB default it maps and faults in every array of every
  stage, 13-16% slower; at 4 MiB it costs ~10% on meshes whose arrays are
  larger. Not used: removing the small allocations fixed the cause.
  Topology-only data (the limiters' stencils) is built once per run, by
  the driver.
- **OpenMP threads keep the serial arithmetic** (v0.3.5, Task 29). The
  dumps are bit-identical at any thread count and from the build without
  OpenMP (`-DHYDRO_OPENMP=OFF`: the same sources, pragmas only; the
  thread count from `OMP_NUM_THREADS`, no deck key). The rules:
  - Loops over cells that write only cell c's entries, and loops over
    nodes, run as `#pragma omp parallel for schedule(static)`, one
    parallel region per loop, none nested.
  - A sum into a node from its cells (the Newton assembly of M_p, J_p and
    B_p and its nodal flux, the initial guess) is a **gather**: each node
    sums its own terms over `mesh::node_corners`, which lists them in the
    order the serial loop over cells added them. No atomics, no per-thread
    copies summed afterwards. The nodes themselves are visited in
    `NodeCorners::order` (first reached by a loop over the cells), which
    changes no sum and keeps the cells a gather reads close in memory: in
    the z-layer node numbering a thin mesh (Sod 200x2x2) would otherwise
    stream its cells four times per pass: serially, the gathers cost 18%
    on Sod and Noh in node-number order, 7-14% in this one (2-3% on the
    2D decks).
  - Reductions are min and max only (Newton residual and step, the flux
    scale, the speed, `cell_thermo`'s energy scale, `stable_dt`'s dt),
    exact in any order. No sum over cells or nodes becomes a reduction.
  - Order-dependent, cheap work stays serial: `bc::wall_constraints`
    (Gram-Schmidt in face order), the boundary pressure forces (list
    order), building the topology (once per run), dumps, probes.
  - No exception leaves a parallel region (it would call
    `std::terminate`): `cell_thermo` records the failing cells and, after
    the loop, throws for the lowest, the one the serial loop stopped at,
    with the same message.
  - No heap allocation inside a parallel region (each thread allocating
    would get its own glibc arena, the fragmentation above): arrays are
    sized before the loop; the SP-V limiters keep the range of their
    controls as they go (the first smallest and the last largest, as
    `std::minmax_element`) instead of a vector of controls per cell.
  - `EnergySource` is called from threads at once: it must be safe to call
    concurrently and must not throw.
  libgomp's threads spin while waiting, so an oversubscribed machine slows
  down many times over (ctest's 4 jobs at 4 threads each: Saltzman from
  seconds to minutes), and so does any outside load (a browser playing a
  video made 4 threads 2-3x slower than 2; `OMP_WAIT_POLICY=passive`
  degrades less). ctest therefore runs every test at
  `OMP_NUM_THREADS=1`; the thread-count test sets its own. On this 2-core
  machine, 2 threads: 4 (the hyperthreads) are within 5% of 2 on the 2D
  decks and 11-17% slower on the small Sod and Noh ones.

- **MPI ranks keep one rank's arithmetic** (v0.4, Task 40). Every dump on
  any number of ranks is the one-rank dump, bit for bit, and so is the log
  (the gate's item 7; rule 3 of "Ordering" below). The design:
  - *A rank's mesh* (`Forest::mesh`, `mesh::Partition`, paper Sec. 4.2.2):
    its leaves, a contiguous run of p4est's order (Sec. 4.1.2), and p4est's
    full ghost layer (every other rank's leaf touching one of them), all in
    global order, so that a node's gather over its cells, a face's first
    reaching cell (its owner) and every per-face scatter run in global
    order. Each ghost is complete, as on its owner: which of its edge
    midpoints and face centers are nodes, and whether the leaf across each
    side is coarser, come from the owner (24 bits, `p8est_ghost_exchange_
    custom`); a ghost's far hanging node that is no local leaf's corner is
    added after the corners. A ghost's face whose other cell is not local
    (external) belongs, as on one rank, to the lower of the two in global
    order, which is the leaf across iff the octant level with the ghost
    across is before it (an octant's descendants are contiguous in p4est's
    order); its nodes then take that leaf's order (level, coarser: the
    quarter of its split side, finer: its side). So every local cell's
    nodal face vectors, volume, centroid and thermo are its owner's, bit
    for bit; a node is internal if it is a node of one of the rank's
    cells (all of its cells are then local), external otherwise; it is
    owned by the rank of the lowest cell that has it as an octant corner
    (the paper's rule), which numbers it on one rank, so a rank's owned
    nodes in local order are in global order.
  - *What is synced* (`src/sync/`, the halos of `mesh::Partition`): each
    rank computes every local cell and node, and a value is exact where its
    inputs are: on its cells and internal nodes. The rest comes from the
    owners: V_p at the external nodes after every nodal solve (inside
    `nodal_velocities`), which makes each ghost's Green gradients,
    impedances, entropy-limiter decision, corner forces and update its
    owner's, so a Lagrangian step syncs nothing else; the SP-V factors
    (a ghost's C(P(c)) reaches beyond the rank); in the remap, the
    limited least-squares gradients, the FCR coefficients each round and
    the state after each substep (external faces carry no flux); the AMR
    criterion's refine requests before each buffer layer; the initial
    state; in a regrid, the old and new cells' fates, item 3's flagged
    sides, each Alg. 2 and item 3 level's moved positions, the new nodes'
    positions and velocities, a blamed family (reported to its owner) and
    the held regrid's rings (one neighborhood per round).
  - *Reductions*: min and max (`cell_thermo`'s energy scale, the Newton
    residual, flux scale, step and speed, dt), integer sums (counts) and
    any; never a sum of doubles. Sums of doubles run in global order on
    gathered values: the energy spike's mass, the wall planes of the
    remap's ghost images (each face's terms replayed in global face
    order), the AMR conservation totals. Ids in messages are global.
    Every collective of the numerical code goes over the ranks of the mesh
    it works on (`mesh.hpp`'s wrappers of `sync`): a mesh with no
    partition is whole on this rank and involves no other, even when the
    program runs on several (a forest of `Forest::Ranks::ThisRank`, as the
    tests' references).
  - *Collective failure*: a check that fails on some ranks fails on all
    with one message, or the others would wait at their next collective
    call: `cell_thermo` throws for the lowest failing cell over all ranks
    with its owner's message (so the first-order retry is collective), the
    Newton iteration, the remap's substeps and the regrid's retries and
    errors are global decisions, the initial state fails with the lowest
    rank's error, a dump write with rank 0's. As a safety net, a rank that
    meets an exception the others did not (a bug) aborts the run after a
    minute (`sync::after_error`), rather than hanging.
  - *Repartition* after each regrid that changes the mesh, and after the
    initial refinement and adaptation (`Forest::partition`, `amr::
    repartition`): even by leaf count, each family of 8 on one rank, so it
    can be coarsened; each cell's state and its nodes' positions and
    velocities travel with it (`p8est_transfer_custom`) and the mesh is
    rebuilt. A regrid itself keeps leaves on their ranks.
  - *One rank only*: the structured mesh (no MPI on the hand-rolled mesh,
    above) and probes (their ids are one rank's) are refused on several
    ranks. Dumps and the log are rank 0's.
  - *Not done*: load balance beyond leaf counts (a coarse cell and a fine
    one cost alike), overlap of communication and computation, and
    `find_walls`' gather of every wall face per call, which is O(N) on a
    thin slab; speed was not the aim (the gate's item 7 is bit-identity).
    Measured anyway: on this machine's two cores, 2 ranks run the forest
    benchmark decks 1.6-1.8x faster than one, a little faster than 2
    threads (`NOTES.md`, "Task 40").

- **v0.4 setups**, decided in Task 31 from paper Secs. 4-6 (the
  algorithms, not only the headings) and the p4est/libsc v2.8.8 sources.
  The four questions marked "Luca" were his choices on 2026-12-20, each
  the recommended option; the rest are ours. The gate is in
  `roadmap.md` ("v0.4 gate"), proposed here and agreed by Luca the same
  day.
  - *Remap scope (Luca).* The paper has no Lagrange-AMR without remap.
    Refining needs an ALE step first: the edge-hanging nodes of a face
    are moved to the midpoints of their octant corners, and the state is
    remapped onto the moved mesh with the swept-face remap of Sec. 3.
    Coarsening moves the nodes of the 8 cells to where refinement would
    have put them (Alg. 2), and the same remap follows. Both then use the
    AMR remap of Sec. 5.2 onto the new cells. The paper's conclusion
    says it outright: "a pure Lagrangian-AMR method does not actually
    exist, and is really an ALE-AMR method". The indirect Euler-AMR is a
    Lagrangian step plus the swept-face remap back to the reference mesh.
    So **single-material remap is in scope** for v0.4: Sec. 3.2's swept
    faces, 3.4-3.7 (conservative remap, the ALE CFL, flux correction,
    total-energy correction) and Sec. 5.2, with one material.
    **Out of scope**, as before: multi-material remap (Sec. 2.4, 3.1,
    3.3, the masked gradients of Sec. 5.2) and free ALE rezoning (Part
    II). The paper iterates coarsening with a line-sweep disentangler
    from Part II, which we don't have. Instead, **guarded coarsening**: a
    group of 8 is coarsened only if every cell the repositioning touches
    stays valid (each corner volume `(x_p - x_c) . n_cp / 3` positive).
    Otherwise the 8 stay fine, and the run logs the group and its step.
    Euler-AMR never needs the guard, since its reference cells are
    regular, but the check runs there too.
  - *Gate problems (Luca).* The paper's triple point (Sec. 6.5) is
    multi-material and run in Euler-AMR only, so it leaves the gate. In
    its place: **Sod-AMR** (Sec. 6.2) and the **Woodward-Colella blast**
    (Sec. 6.3), in both AMR modes, for parity with the paper; and our
    v0.3 **cylindrical Sedov on an AMR quarter plane**, a 2D AMR check
    with an exact solution. The paper's spherical Sedov on an eighth
    sphere (Sec. 6.4, a 4-tree connectivity refined to level 3 at t = 0)
    is 3D and goes to v0.5. Setups:
    - *Sod-AMR:* our Sod (gamma = 1.4, (1, 1) and (0.125, 0.1) split at
      x = 0.5, outflow ends, symmetry walls on the sides, t = 0.2) on
      [0, 1] x [0, 0.02]^2. The AMR base is 50 x 1 x 1 cubic cells with
      lmax = 2, so the finest level is 200 x 4 x 4 (the paper's grid,
      with cubic cells). The comparator is the same domain refined
      everywhere, uniform 200 x 4 x 4.
    - *Woodward-Colella:* gamma = 1.4, rho = 1, P = 1000 on x < 0.1,
      0.01 on [0.1, 0.9], 100 beyond, at rest, on [0, 1] x [0, 0.008]^2,
      walls at both ends (the original setup; the paper doesn't say),
      t = 0.038. The AMR base is 125 x 1 x 1, lmax = 2, finest 500 x 4 x
      4. The paper's text says "1x1x250" for the base; its Fig. 24 and 26
      captions say 1 x 1 x 125, which is also "4x coarser" than 500. We
      follow the captions. With no exact solution, the reference is our
      uniform 500 x 4 x 4 Lagrangian run at order 2, as the paper's. The
      paper excludes [0.7635, 0.7645] around its density spike from the
      error. We exclude a window of the same width (0.001) centred on our
      reference's own spike, since the spike's position is not ours to
      assume.
    - *Sedov-AMR:* v0.3's quarter plane (`decks/convergence/sedov_*`,
      E = 0.246019 per unit length, t = 1). The AMR base is 30 x 30 x 1,
      lmax = 2, so the finest in-plane cell is v0.3's 120 mesh. The
      comparator is v0.3's uniform 120 at order 2 (L1 3.050e-2, shock
      1.000, since Task 49d; 1.930e-2 before, and 1.896e-2 against the
      first Sedov oracle, until Task 46b: the value re-measured, the
      bound's wording unchanged).
      In Lagrange-AMR it is gated, in Euler-AMR reported: at lmax = 2 the
      paper's own Euler-AMR under-resolves the shock (Fig. 29).
    - *AMR parameters,* the paper's: criterion **Ao2** (Sec. 5.3.2) at
      **T = 0.02**, the value its conclusion settles on, with Adiff at
      0.05 reported next to it. Coarsening threshold `eps_T T`, eps_T =
      1/5 (Sec. 5.3.3). A 1-cell buffer of refined cells (Sec. 6.1), and
      regridding every 10 steps. Second-order hydro (SP-V) and
      second-order remap. The paper checked a 10-step stride against no
      striding on Sod; we do the same check before relying on it.
    - *Error metric:* our L1 (v0.2/v0.3: per unit cross-section, or per
      unit length of slab for Sedov), so the tables stay comparable. The
      paper's metric (RMS on the oracle's grid, in %) is reported next to
      it for parity with its Fig. 20: its Lagrange-AMR Sod plateaus at
      ~3.9% and Euler-AMR at ~4.9%, from ~400 cells (read off the
      figure).
  - *Mesh layout (Luca).* The solver hard-codes hexahedra:
    `kNodesPerCell`, `kFacesPerCell`, `kNodesPerFace`, `kHexFaceNodes`,
    about 170 uses across hydro, limiter, gradients, timestep, bc, io and
    the driver. With hanging nodes, a cell is a polyhedron with 6-24
    faces of 4-8 nodes (Sec. 4.2.3). A coarse face next to 4 fine cells
    becomes 4 faces, and a face with refined edges gains edge-hanging
    nodes. So the backlog's "the solver untouched" cannot hold. The
    **Mesh goes CSR first**, as its own task before the forest: cell to
    nodes, cell to faces and face to nodes as flat arrays with offsets
    (the `NodeCorners` layout). A cell keeps its first 8 nodes as its
    octant corners, in the p4est order (Sec. 4.2.3; the hand-rolled
    generator's order maps onto it once), and the hex constants go. This
    is done on the hand-rolled mesh, where every dump must stay
    **bit-identical** to Task 26's reference (`scripts/benchmark.py`).
    The hex case must visit the same operations in the same order, so
    bit-identity ends at the forest switch, not before. Eq. 5 is already
    written for N_f nodes. Padded fixed arrays (24 x 8) were rejected:
    4-6x the connectivity memory, and every loop still skips padding.
    *Done in Task 32* (layout in `mesh.hpp`): flat corners g (a cell's
    nodes), cell faces j and face corners e (a cell face's nodes, outward
    from the cell, each naming its corner g), so per-corner and
    per-face-corner data are flat arrays too (`FaceVectors`,
    `FaceCornerValues`, `CornerState`, the corner forces). **One change
    from the above: the hand-rolled generator keeps its own corner order**
    (the bottom quad counter-clockwise, then the top), not p4est's. In
    p4est's order (corners 2 and 3, 6 and 7 swapped) the dumps differ
    (tried: Sod 200 at both orders). Four sums run over a cell's corners
    in storage order: the volume (sum of r_k . n_cp), `update_cells`'
    force and power, the node average x_c (and the dumps' centroids), and
    `stable_dt`'s dV/dt. Eight terms added in another order round
    differently. The solver never reads the corner order. In both
    producers a cell's first 8 nodes are its octant corners, in the
    producer's order: p4est's on the forest (Task 34), where the code that
    needs octant geometry (Sec. 5.1's node placement) lives, and runs on
    forest meshes only. Per-cell buffers are sized by
    `mesh::kMaxCellNodes` = 26 (an octant with all 12 edges and 6 faces
    hanging), checked by `node_corners`. Faces have no bound:
    `face_area_vectors` works in the caller's array.
  - *The hand-rolled mesh (Luca)* stays as a second producer of `Mesh`
    next to the forest. It keeps the Task 26 reference dumps
    reproducible, and it keeps Guderley's merged axis nodes, which have
    no clean forest equivalent (a forest node on the axis would need
    merging by position, and again after every refinement there). Every
    other v0.3 deck moves to the forest, Kidder included (r in [0.9,
    1], no axis). AMR needs the forest. Guderley has no AMR in v0.4.
  - *p4est and libsc:* both at **v2.8.8** (the latest tags on
    2026-12-20), through `FetchContent` by git tag, libsc declared first.
    p4est's CMake skips its bundled libsc submodule when an `SC::SC`
    target already exists, so one libsc serves both. 3D only:
    `enable_p8est` on, `enable_p6est` off. Their tests and examples off
    (`SC_BUILD_TESTING`, `SC_BUILD_EXAMPLES`, `P4EST_BUILD_TESTING`,
    `P4EST_BUILD_EXAMPLES`). `SC_ENABLE_MPI` follows the existing
    `ENABLE_MPI` option, **OFF** until the MPI task. p4est is C, so the
    project enables `C` too. zlib: libsc uses the system's if
    `find_package(ZLIB)` finds it (installed here), else builds its own;
    jansson is optional and left off. MPI itself is a system package
    (OpenMPI 4.1.6 here). It is the one exception to "nothing beyond the
    compiler and CMake", flagged when MPI is switched on, and the
    `ENABLE_MPI=OFF` build never needs it. A new module `src/forest/`
    (CMake target `forest`) is the only code that includes p4est
    headers. It links `mesh` and `P4EST::P4EST` and produces a
    `mesh::Mesh`; `hydro`, `bc`, `timestep` and `io` never link p4est.
    No p4est call inside an OpenMP region.
  - *The forest behind `Mesh`:* the base mesh is a **brick of trees**,
    one tree per base cell (`p8est_connectivity_new_brick(nx, ny, nz)`),
    not one tree refined to a power of 2. The decks' counts (30, 50, 225)
    are not powers of 2, and the paper's mesh blocks are bricks of trees
    too (Sec. 4). A tree's corner (i, j, k) gets the hand-rolled
    generator's position for node (i, j, k). So every v0.3 mapping
    (graded x, Saltzman's skew, polar without an axis) carries over
    unchanged. Nodes created by refinement are placed by Sec. 5.1 (edge
    midpoints of the parent's corners, face and cell barycenters). An
    initial refinement at t = 0, with no state yet to remap, may place
    them by the mapping instead (as the paper's eighth sphere). Node
    numbering follows Sec. 4.2.3, from `p8est_iterate` over faces,
    edges and corners (their `is_hanging` flags). `p8est_lnodes` doesn't
    fit: it numbers only independent nodes and interpolates hanging
    ones, while a Lagrangian hanging node is a real node that moves.
    `face_boundary` comes from the brick's outer tree faces, the same
    six side tags. The forest hands back `Mesh` plus, per cell, its
    tree, octant level and global index, and per node, whether it hangs.
    The ghost layer (one layer of cells sharing a node, Sec. 4.2.2)
    arrives with MPI.
    *Done in Task 34* for a forest with no refined leaf
    (`Forest::mesh`, `forest.hpp`). Cells in p4est's leaf order, each
    corner at the brick lattice point of its tree, placed by
    `mesh::structured_node_position`, the generator's own function, so
    the two producers' nodes are bit-identical. Nodes and faces are
    numbered in the order a loop over the cells, then their corners
    (faces), first reaches them: the paper's first pass (Sec. 4.2.3),
    with no external cells on one rank. A face is owned by the first cell
    to reach it, the lower-numbered, as on the structured mesh. The
    forest hands back `ForestMesh`: the `Mesh`, each cell's tree and
    level. The global index (equal to the local one on one rank) and the
    hanging flags wait for MPI and Task 35, the tasks that use them.
    The deck chooses the producer, `mesh.producer`: `"structured"` by
    default, `"forest"` in every deck of `decks/` except Guderley's. A
    forest on a polar axis is a deck error. Tools that read the
    structured numbering (`plot_kidder.py`'s probes,
    `plot_taylor_green.py`'s mesh panel) run their decks on the
    structured mesh. Tests that address cells by structured position map
    them through a centroid match.
    *Done in Task 35* with hanging nodes, one change from the above: the
    nodes and faces are found by their **lattice points**, not by
    `p8est_iterate`'s `is_hanging` flags. A brick's trees all share one
    orientation, so each leaf's corners have integer coordinates in one
    lattice (`P8EST_ROOT_LEN` per tree), every node is a corner of some
    leaf, and 2:1 balance leaves no other point of a leaf's boundary to be
    a corner of another than its 12 edge midpoints and 6 face centers. A
    cell's nodes are then its 8 corners in p4est's order and those of the
    18 points that are nodes (the paper's augmented cell, Fig. 6, without
    the unused ones); a face is matched across its two cells by its axis
    and its center. The same numbering as Task 34 (the uniform forest's
    dumps are unchanged), and on one rank the same mesh the paper's three
    passes build; the MPI task gives the ghost octants lattice points too.
    A side against four finer leaves is four quads in the side's corner
    order; otherwise one polygon with its edge-hanging nodes, 4 to 8 nodes.
    `ForestMesh::node_hanging` marks the hanging nodes. Nodes inside a tree
    at t = 0 are placed by the box's mapping (`mesh::structured_position`
    at fractional lattice points; on a polar box, on the arcs). The deck's
    `mesh.refine` refines by the mapped center of each leaf, then balances.
    `Mesh::cell_face_side` names the octant side of each cell face, so
    `lambda_c` (largest face area) takes a split side's four parts together:
    otherwise a coarse cell with all six sides split would get 4x its edge.
    On hexes it is the same arithmetic.
  - *Thin slab on the forest:* p8est refines isotropically, so a 2D
    problem refined to level l has 2^l cells in z, as the paper's Sod
    (1 x 1 x 50 refined into a 4 x 4 x 200 slab). The z walls are
    symmetry, so the solution stays z-independent to round-off. That is
    the "thin-slab mode checked on the forest" of the acceptance task.
    Task 40b found it holds only if every operation keeps the layers
    alike: the remap's least squares did not (fixed, "Remap" below), and
    on Sedov and Woodward-Colella SP-V's velocity factor and the remap's
    FCR still amplify the layers' round-off, AMR or not (`NOTES.md`,
    "Task 40b"). On Sedov it stays so: neither of Tasks 40c and 43's
    splits of the factor ("Limiter: SP-V split") was adopted. The FCR's was fixed in Task
    42 ("Remap", *FCR*), and in Lagrange mode the scheme itself reaches
    item 6's bound at Woodward-Colella's spike, without AMR. So item 6 is
    gated on Sod-AMR (both modes) and on Woodward-Colella Euler-AMR (since
    Task 42), and reported on the others (Luca, 2026-12-27; `backlog.md`,
    Tasks 40b and 42).
    It costs 2^l in z where refined, accepted (the paper's way); p6est
    (2D refinement over columns) was not taken, since it would be a
    second mesh path to drop again in v0.5.
  - *Ordering, and the bit-identity rule after the switch.* p4est numbers
    a brick's trees along a space-filling curve
    (`brick_linear_to_xyz`) and octants in Morton order within a tree.
    So even a uniform forest numbers cells differently from the
    hand-rolled mesh, every node gather sums in a different order, and
    the dumps match only up to a permutation and round-off. The rules:
    1. *Across the switch:* a v0.3 deck on a uniform forest is compared
       with the hand-rolled run cell by cell, matched by centroid. ctest
       holds the small decks (Sod, Noh, Saltzman, Kidder 10,
       Taylor-Green, Sedov 30, LeBlanc layer 225) to a relative density
       difference of **1e-10**. Any larger difference must be traced
       (with `--probe`) to a discrete switch, such as SP-V's near-rest
       test or a Newton iteration count, before it is accepted; an
       untraced one is a bug. The gated v0.3 quantities (L1, shock
       radii, entropy) must agree to the digits `vv_catalog.md` prints,
       at both orders.
       *Task 34:* every deck within 1e-10 except Noh at order 1, 1.2e-9.
       Traced: in the cold gas ahead of the shock, eps = E - |V|^2/2 is
       the round-off of 0.5 - 0.5, +1 ulp in one producer's cell and -1
       ulp in the other's, so `cell_thermo` keeps a sound speed of 8e-9
       in one and clamps it to zero in the other. One node then takes a
       2.5e-9 velocity precursor in one run only (`NOTES.md`, "Task 34").
       Accepted, and held at 1e-8 in ctest.
    2. *Threads:* unchanged. Every forest dump stays bit-identical at 1,
       2 and 4 threads and from the build without OpenMP (Task 29's
       rules carry over to the CSR loops).
    3. *Ranks:* MPI runs **bit-identical to one rank**, AMR runs
       included, stricter than the roadmap's "where the reductions
       allow". The only reductions are min and max (exact in any
       order). Each node's gather sums its corners in **global cell
       order**, not in local order. Dumps are written in global cell
       order. With identical values, the AMR flags and the 2:1 balance
       are identical too. If an operation can't keep this, the task
       stops and reports; the rule is not loosened in passing.
       *Held in Task 40* with no operation changed but the order of AMR
       item 3 (below), which changes no run checked: how, in "MPI ranks
       keep one rank's arithmetic"; the checks in `NOTES.md`, "Task 40".
    4. *References:* Task 26's hashes stay valid for the hand-rolled
       producer and are never rewritten. The forest gets its own
       reference, `tests/reference_dumps/forest/hashes.json`, written
       once when the uniform-forest task is done, and never rewritten
       after that.
  - *Open where the paper is silent*, decided in the task that meets
    them: the node average x_c of a cell with hanging nodes (all of its
    nodes, or its 8 octant corners: the thesis's Eq. 2.3 predates
    hanging nodes). **Decided (Luca, 2026-12-21): all of its nodes**,
    hanging ones included; Task 35's linear-field test of the Green
    gradient checks it, and if it fails the task stops and reports
    rather than switching to the corners.
    *Checked in Task 35:* the test passes (thesis App. A.2: nodal values of
    a linear field give its exact Green gradient on any closed polyhedron,
    and the reconstruction about x_c gives the field at every node when
    P_c is its value at x_c, as `initial_state` samples it). Found on the
    way, for Luca: x_c over all nodes is not the volume centroid of a cell
    with hanging nodes. A cube with one split side has 13 nodes and x_c
    0.19 of its edge towards that side (the corners' mean is the
    centroid). On the uneven Sod (x >= 0.6 refined), against the same 2x
    jump with no hanging nodes (`x_segments`): equal to 3e-13 at order 1,
    and at order 2 1.2% apart in the density of the jump's coarse cell
    (L1 6.62e-3 against 6.60e-3); a temporary corners-only x_c brought
    order 2 back to 5e-13. So the hanging nodes change a 1D flow only
    through x_c. Kept as decided; whether to revisit is Luca's call
    (`NOTES.md`, "Task 35"). The least-squares gradients of the remap at
    domain boundaries (the paper blames its Euler-AMR's loss of 1D-ness on
    them, Sec. 6.2): **decided in Task 36**, ghost images at walls ("Remap"
    below). How the timestep's previous-step V_p (Task 23d)
    and `node_velocity` carry across a regrid: **decided in Task 37**, a
    new node takes the mean of its parent's corners' V_p, the same mean as
    its position; every other node keeps its own ("AMR" below). The
    refinement criterion on the first steps, before any V_p exists:
    **decided in Task 38**, an initial adaptation at t = 0 ("AMR criteria"
    below).

- **Remap** (Task 36): the single-material swept-face remap of paper Sec.
  3.2 and 3.4-3.7, module `src/remap/` (links `mesh`, `bc`, `hydro`), and
  the indirect Euler mode that uses it (deck `ale`). From the paper unless
  marked "our choice"; the paper's own details are thin (Sec. 3.4 defers
  the momentum basis to [38, 39], Sec. 3.6 the FCR coefficients to [39],
  neither available here). **Accepted by Luca (2026-12-21)**, as
  recommended after review: the ghost images at walls, the per-face FCR
  coefficients, the linear-field test as O(delta^2), Cartesian momentum
  and halving sub-steps; the paper's surrogate prisms kept (exact
  swept-region centroids noted as optional Task 36b, `backlog.md`).
  - *Geometry.* Each face is split into the triangles (p, p+, p*_f) of Eq.
    5 (p*_f the mean of its nodes, as `face_area_vectors`), so the swept
    triangles tile the same face-split cells whose volume the Lagrangian
    step uses. A triangle's swept volume is the closed region between its
    old and new positions, its three sides the bilinear surfaces between
    old and new edges; our choice: each side's volume term is the mean of
    its two triangulations, the same from either neighbor, so that over a
    cell the sides cancel and the swept volumes sum to the cell's volume
    change (tested to 1e-14 of V on the three-level mesh). Positive when
    the triangle moves out of the face's owner. The donor is the
    neighbor for V > 0, else the owner (Eq. 10). *Our choices at
    boundaries:* wall faces (symmetry, piston) sweep nothing; on outflow
    and pressure faces the owner is the donor either way (what leaves is
    lost, what enters takes the owner's value).
  - *Quantities* (Sec. 3.4): m, m V, m eps and m |V|^2 / 2 per cell,
    reconstructed per unit volume. The new velocity is the new momentum
    over the new mass, the new specific total energy (E + K) / m: that is
    Eq. 17's correction (E_corr + |P|^2 / 2m = E + K), so total energy is
    conserved. *Our choice:* the momentum's Cartesian components, not the
    flow-aligned basis of [38, 39] ("not expanded upon" by the paper);
    revisit if an off-axis flow shows grid imprinting from it.
  - *Centroids.* The reconstruction is about each cell's **volume
    centroid** (of the face-split cell, from its tetrahedra (x_c, p, p+,
    p*_f)), as the paper's C_c, not the hydro's node average x_c.
  - *Gradients* (our choices where the paper says only "least squares on
    a nodal stencil"): the stencil is C(P(c)), the weights 1 / |d|^2, the
    3 x 3 normal matrix inverted on its range (eigenvalues below 1e-12 of
    the largest dropped, so a one-cell slab gets no gradient across it).
    **At walls, ghost images** (the open question of "v0.4 setups"): the
    mirror image of each c' in C(P(c)) across each set of walls on which
    c and c' share a node (the cells across the walls that would share a
    node with c), with c''s scalars and its momentum reflected. Without
    them a wall cell's stencil is one-sided, a 1D field gets a transverse
    gradient there, Barth-Jespersen limits the wall cells differently from
    the interior, and the flow stops being 1D. Measured on Sod 200 x 4 x 4
    in Euler mode, second-order remap: without the images the cells of
    one column differ by 6.5e-3 in density and |v_y| reaches 4e-4 (the
    paper's Sec. 6.2 loss of 1D-ness); with them 2e-13 and 2e-15, and the
    L1 drops a little (3.753e-3 to 3.710e-3). Exact for a linear field
    whose gradient is parallel to the walls a cell touches.
    **Coarser cells left out of the fit** (Task 40b, our choice): on a
    forest mesh a cell's fit skips the cells of C(P(c)) of a lower level
    (`Mesh::cell_level`, from `Forest::mesh`, ghosts included), with their
    images. Barth-Jespersen's controls, the FCR's bounds and the AMR
    remap's bounds keep them. A coarser cell's centroid is off a finer
    cell's axes (h/2 in each direction it is wider, its wall images 3h/2),
    so the fit read the curvature of a field varying along the slab as a
    gradient across it: on the gate's Sod Euler-AMR the level-1 cells next
    to a level-0 cell got a density gradient (-1.9e-2, -8.1e-4, -8.1e-4),
    4% across the slab, mirror-symmetric (no transverse velocity yet). A
    refined cell's children (Sec. 5.2, the gradient at their centroids),
    and the remap's fluxes where they sample it off the cell's center,
    then parted the slab's layers: 1.3e-4 in density at one regrid, 1.7e-3
    at another; the next hydro step turned that into transverse velocity
    (gate item 6, and the loss of 1D of the paper's Fig. 22). Without the
    coarser cells every stencil of a slab whose flags are symmetric is
    symmetric across it (same-level cells with their images, finer ones by
    halves of a family: 2:1 balance), so a field varying along the slab
    gets no gradient across it; and the fit stays exact for linear fields,
    a cell's siblings or their children spanning every direction. Only
    cells with a coarser neighbor change, so uniform meshes and the
    hand-rolled mesh are unchanged bit for bit (no reference dump uses a
    remap). The Ao2 criterion's "amr" gradients are these fits too.
  - *Limiter:* Barth-Jespersen on each of the six quantities separately,
    controls over the stencil (ghosts included), extrapolations at c's own
    nodes, reference c's value (as SP-V's P, Sec. 3.3: "evaluated at the
    nodes of c").
  - *Surrogate prisms* (Sec. 3.3, one material): the tetrahedron (p, p+,
    p*_f, x_d) of the donor's volume centroid, cut parallel to the
    triangle so that the part next to it has volume |V|; its centroid is
    x_d + (1 + s + s^2 + s^3) / (1 + s + s^2) (G - x_d), s = (1 - |V| /
    V_T)^(1/3), G the tetrahedron's centroid (no cancellation as V -> 0).
    The prism exists only for |V| < V_T, and then every donor's
    first-order update is convex too (the tetrahedra tile the cell), so
    that condition is **our ALE CFL** (Sec. 3.5's delta_1 > 0 is implied).
    When a triangle breaks it, the move is split in substeps, positions
    interpolated linearly, halving until each fits (at most 10 halvings,
    else the remap throws: a cell not star-shaped about its centroid).
    V_T is a third of the triangle's area times its distance to the
    centroid (h/2 in a cube), so one remap moves a face at most h/6: Sod
    in Euler mode at CFL 0.25 needs two remaps in most steps (406 for 214
    steps).
  - *FCR* (Sec. 3.6-3.7). Eq. 15 scales a cell's whole correction by one
    d_c, which would not be conservative (each face's correction is
    shared by two cells); the paper takes the coefficients from [39].
    *Our choice* (**changed in Task 42**, accepted by Luca 2026-12-28 as
    the task's candidate): each face's corrections are scaled by two
    coefficients, each the lesser of its two cells'. Write the corrected
    internal energy (Eq. 17) as E + H: E the internal energy remapped,
    H = K - |P|^2 / 2m the kinetic energy the momentum projection loses
    (H >= 0 at first order, Ref. [40]).
    - theta, on the mass, momentum and kinetic energy corrections: d_c is
      the largest value in [0, 1] such that the density stays within the
      old densities' range over C(P(c)) for *any* coefficients of its
      faces up to d_c (the incoming and outgoing corrections bounded
      separately, as Zalesak), and Eq. 18's lower bound holds with E at
      first order: E_L + H(d) at least the old minimum of rho eps times
      the volume, d_c on all its faces (Eq. 18's quadratic without the
      internal energy's correction). That second bound binds only where H
      alone breaks Eq. 18, which phi cannot mend. A cell that its
      neighbors' lesser coefficients still put below it gets d_c = 0,
      until none does (a safety net: the bound was set with d_c on all
      the faces, and H is not monotone in them).
    - phi, on the internal energy's correction: g_c is the largest value
      in [0, 1] such that, for any coefficients of its faces up to g_c, E
      stays at most the old maximum of rho eps times the volume, and E +
      H, with theta's H, at least the old minimum (Eq. 18).
    Every bound holds at first order: E_L is a convex combination of the
    donors' rho eps, and H_L >= 0. **H is not bounded above**: it heats
    the cell at first order too, so the upper bound applies to E (Eq.
    16's form, the paper's "usual FCR condition"), as first order meets
    it; the paper bounds E + H on both sides and takes [40]'s word that
    first order bounds it, which holds below only.
    *Why* (`NOTES.md`, "Task 42"): until Task 42 one coefficient per face
    scaled every correction, by Eq. 18's bounds on E + H on both sides
    (the upper one dropped where first order failed it). A bound on E + H
    has a margin that carries E's round-off (eps e) but moves through H on
    the kinetic scale (v . dP): in hot gas near rest a coefficient set by
    it moved by about e / K times the round-off, and scaled the momentum
    correction with it. At a wall cell, hot, near rest and the maximum of
    rho eps, whose momentum correction heats it through H, the hydro step
    fed that back with a gain of about 1 / Mach: a uniform Woodward-Colella
    Euler slab's z layers parted to 3.6e-5. Each coefficient now compares
    a margin with a slope of its own scale (densities for d's density
    bound, internal energies for g), so it moves its corrections by the
    round-off its inputs move by; only theta's fallback compares an
    internal-energy margin with H's slope, where H alone breaks Eq. 18
    (mostly where K ~ E). The same slab stays within 4.1e-12. On the v0.4
    gate every Lagrange L1 holds to its printed digits, every Euler one
    drops a little, Woodward-Colella Euler-AMR's z layers end 2.4e-12
    apart (8.2e-6 before), and the safety net zeroes no cell in any run
    (`vv_catalog.md`, "Euler-AMR against the v0.4 gate").
    Each bound is widened by 1e-12 of its scale (density times volume,
    internal energy times volume, times the mass in Eq. 18's quadratic)
    and the safety net checks at 1e-11: where a quantity is uniform its
    bound holds to round-off only. Without the band, where the pressure
    (so rho eps) is uniform across a contact, d_c followed the sign of the
    round-off; with the check at the band's own width a cell at its
    quadratic's root was zeroed or not by round-off, and Sod's columns
    drifted 3e-4 apart (Task 36, both fixed).
  - *Linear fields.* The surrogate prism has the swept region's volume
    but not its centroid (they differ by O(delta) for a displacement
    delta), so Eq. 11 is not exact for a linear field. The second-order
    remap's error on a linear field is O(delta^2) per remap (ratio 3.6
    when delta halves, first order 1.9), tested in place of the backlog's
    "exact at second order". The least-squares reconstruction itself is
    exact.
  - *Indirect Euler* (deck `ale.mode = "euler"`, `ale.remap_order`): after
    each step of the deck's scheme, the remap back to the initial mesh's
    node positions (bit for bit). dt comes from the controller as before
    (its volume criterion takes the step's V_p on the initial mesh), and
    the step's mean V_p still goes to the next step (SP-V's
    pressure-boundary controls). No piston (a deck error): its wall would
    leave the initial boundary. The remap runs in OpenMP loops under Task
    29's rules (per-face fluxes, per-cell gathers over the cell's faces in
    order, only min/max and integer-count reductions), so its dumps are
    bit-identical at any thread count.

- **AMR** (Task 37): regridding of a forest mesh in Lagrange mode, paper
  Secs. 5.1, 5.2 and 5.4 with one material on one rank, module `src/amr/`
  (links `forest`, `remap`, `hydro`), driven by the deck's `amr` block
  (static regions by time until Task 38's criteria). From the paper unless
  marked "our choice".
  - *Topology* (`Forest::adapt`): one flag per leaf, +1, -1 or 0; refine
    once, coarsen a family whose 8 leaves all ask (none of them just
    refined), then 2:1 balance. The balance refines a leaf at most once (the
    forest was balanced, and refining every leaf once is balanced too). A
    family that the balance splits again counts as kept. Each new leaf's
    ancestry (kept, refined with its child id, coarsened with its 8
    children) comes from the leaves' (tree, level, coordinates) before and
    after. A trial adaptation runs on a copy of the forest (the copy shares
    the immutable connectivity), so a refused coarsening can be redone
    without it. `ForestMesh` gains each cell's origin and each node's
    lattice point, so old and new nodes are matched by lattice point.
  - *Preprocessing, Alg. 2:* for each coarsened family, coarse level by
    coarse level from the coarsest, the old nodes at its coarse cell's 12
    edge midpoints, 6 face centers and center move to the mean of the
    coarse cell's corners around each point (2, 4 or 8). One function
    places every such point, summing the corners in p4est order, so a
    point placed twice (Alg. 1, then Alg. 2 after a refine and a coarsen)
    lands on the same bits.
  - *Preprocessing, item 3, extended (our choice).* The paper moves the
    edge-hanging nodes of a refined cell's faces to their edges' midpoints
    (Eq. 23 needs every non-corner node of the face at a midpoint). The
    same holds for any face whose node set changes. A cell sharing only
    an edge with a refined cell gains an edge-hanging node on two of its
    faces. A cell next to a coarsened family loses some. If such a face
    has another edge-hanging node off its midpoint, p*_f moves and the
    face's volume changes by (Δp*_f · S)/3. So: every octant side of an
    old cell not being coarsened, not split against four finer cells,
    with a node added or removed at its center or on its edges, has its
    edge-hanging nodes moved to their midpoints. In Lagrange mode they
    really are off the midpoints: an edge-hanging node moves with the
    flow, not with its edge's ends.
    *Changed in Task 40:* the cells' moves run level by level from the
    coarsest, not in cell order. A cell's octant corner can be the edge
    midpoint of a coarser cell, which item 3 may move too; in cell order a
    finer cell numbered first read that corner before it moved, and its
    own moved nodes were then off the midpoints of their final edges. By
    level, every corner is final when it is read, which is also what ranks
    need (a coarser cell moving a node may be another rank's). The two
    orders differ only when such a pair is reached finer first: every dump
    checked in Task 40 equals the cell-order build's (`NOTES.md`).
  - *The preprocessing remap:* one `remap::remap` of the state from the
    old positions to the preprocessed ones, at `amr.remap_order`, skipped
    when no node moved (bit for bit).
  - *Alg. 1, new positions:* a node of the new mesh that was a node of the
    old one keeps its preprocessed position (found by lattice point,
    Alg. 1's "if not processed"). A new node is a point of a refined
    parent's 3 x 3 x 3 lattice and takes the mean of the parent's corners
    around it. Volume: each refined parent's children, each coarse cell
    and each kept cell have the volume of what they replace, to round-off
    (Eqs. 19-23), tested by a uniform state staying uniform to 1e-13
    through a mixed regrid of a distorted three-level mesh.
  - *Guarded coarsening (our choice of test).* A cell is valid when every
    tetrahedron (x, p, p+, p*_f) of its face triangles about its volume
    centroid x has positive volume (star-shaped about x, as the remap's
    surrogate prisms need). A family is refused if its coarse cell, or an
    old cell whose nodes its Alg. 2 moved, is not valid. The adaptation is
    then redone without its flags until none is refused. Each refusal is
    counted in the run's summary and logged with the step and time.
    Refinement is not guarded. A tangled child or kept cell, or an old
    cell tangled by item 3 alone, fails the run. *Changed in Task 38:* a
    kept cell that the regrid leaves with the same nodes at the same
    positions is not checked. Lagrangian Sedov leaves darts near its center
    (positive volumes, not star-shaped), which the step allows, and the
    regrid neither sweeps nor remaps such a cell.
  - *Held regrid (Task 38, our choice).* The preprocessing remap sweeps from
    an old cell only if one of its nodes moves, and a cell the flow left
    non-star (not valid at its old positions) cannot donate (its surrogate
    prisms do not exist). So if the preprocessing would move a node of such
    a cell, every flag within 2 node neighborhoods of it is dropped and the
    adaptation redone (3 rings if it comes back, a balance refining from
    further out; the run fails beyond 8). The regrid holds there until the
    flow moves on. Counted in the run's summary ("held off non-star cells").
    It is guarded coarsening's principle carried over to refinement: the
    paper iterates a disentangler instead (Fig. 16), Part II, which we
    don't have. Found on Sedov-AMR, whose first regrid at level 2 met a dart
    next to the center.
  - *Faces that do not move sweep nothing* (Task 38): `remap::swept_volumes`
    returns exactly 0 for a face none of whose nodes move. The formula's
    cancellation otherwise left ~1e-33, which the donor had to fit: a
    non-star cell the regrid left alone failed the ALE CFL at every
    substep.
  - *Simultaneous refinement of neighbors* (Task 38): a cell refined in the
    same regrid as a neighbor one level finer gets, from the neighbor's
    children, hanging nodes at quarter points of its side, off its own
    3 x 3 x 3 lattice. Alg. 1 places them from the neighbor's corners. The
    static regions of Task 37 never refined two adjacent levels at once.
  - *The AMR remap* (Sec. 5.2), on the remap's quantities (m, m V, m eps,
    m |V|^2 / 2) of the preprocessed state. A kept cell keeps them. A
    coarse cell takes its children's sums (Eq. 25). A refined parent's
    children d take, at first order, the parent's quantities times V_d /
    sum V_d. At second order they add V_d g . (C_d - C), with g the
    parent's limited least-squares gradients (`remap::reconstruct`, ghost
    images at walls, Barth-Jespersen) and C the children's
    volume-weighted mean centroid. C equals the parent's centroid to
    round-off, and using it makes the children's sum the parent's to
    round-off whatever the round-off in the volumes. The velocity is
    momentum over mass and the total energy (m eps + m |V|^2 / 2) / m,
    which is Eq. 26's correction, so total energy is conserved.
    *Our choice, a positivity fallback:* the paper relies on
    Barth-Jespersen for positivity, but Eq. 26's correction (the remapped
    kinetic energy minus |P|^2 / 2m) has no sign. If a child's density or
    corrected internal energy per unit volume leaves the range of the old
    values over C(P(c)) (widened by 1e-12 of its scale), all 8 children
    take the first-order values. Counted in the run's summary: 32 of the
    728 refinements in ctest's AMR Sod. Coarsening can only heat
    (Cauchy-Schwarz), so it needs none.
  - *Node data:* a new node's V_p (the last step's, for the timestep
    controller and SP-V) is the same corner mean as its position; other
    nodes keep theirs. The step topology (node corners, SP-V stencils) is
    rebuilt after every regrid that changes the mesh.
  - *Driver:* a regrid after every `amr.stride`-th step (10 by default,
    the paper's), except a step ending on t_end. Each cell is flagged
    towards its target level, one level per regrid. Euler mode too since
    Task 39 (below). Probing an AMR run is refused, since its
    ids change. Everything in `src/amr/` is serial except the remap calls,
    so AMR dumps are bit-identical at any thread count (ctest's thread
    test).
  - *Indirect Euler-AMR* (Task 39). The regrid follows the step's remap
    back to the Euler mesh (paper Sec. 5.4: "the AMR procedure is called
    after the remapping step"), so it adapts a regular mesh. The regridded
    mesh, with Alg. 1's positions, then becomes the mesh every later step
    is remapped back to, and the remap's stencils are rebuilt with it. So
    the Euler mesh is the forest's own geometry at all times, its nodes
    on their lattice points to round-off. On such a mesh item 3 moves
    nothing (every edge-hanging node already sits at its midpoint) and
    the guard never acts. Alg. 2 can move a node by an ulp: a node placed
    by the forest's lattice formula, at t = 0 or by `Forest::mesh`, is not
    always the corner mean to the last bit (1e-16 on Sod-AMR, 3 of 21
    regrids). That runs a preprocessing remap of round-off volumes, which
    is conservative and changes the state by round-off. It is left as is:
    snapping such moves to zero would need a tolerance in the regrid, and
    placing the forest's nodes by corner means would change every forest
    dump. The criterion, flags and AMR remap are those of Lagrange mode.
  - *Boundaries:* the preprocessing moves nodes to means of other nodes.
    On a planar side that stays on the plane. On a curved side (a polar
    box's arcs) it would cut the chord, and an outflow or pressure side
    then loses what it sweeps. No v0.4 AMR deck has one (Sod,
    Woodward-Colella, Sedov's quarter plane are all planar). Revisit if
    one does.

- **AMR criteria** (Task 38): paper Sec. 5.3 with one material,
  `src/amr/criteria.{hpp,cpp}` (`amr::indicator`, `amr::flags`), driven by
  the deck's `amr.criterion` (in place of `amr.regions`). The gate's
  parameters are the paper's (`roadmap.md`, "v0.4 gate"): Ao2 at T = 0.02,
  eps_T = 1/5, a 1-cell buffer, stride 10, lmax 2. From the paper unless
  marked "our choice".
  - *Metrics* (Eqs. 29-32). Per quantity, the RMS over C(P(c)) (c
    included, as the set's definition has it; its term is zero) of the
    differences (Adiff) or of the reconstruction residuals (Ao2), over a
    scale. Adiff's mu = sqrt(A_P^2 + A_rho^2 + A_V^2) (the volume fraction
    is 1); Ao2's mu = sqrt(A_rho(amr)^2 + max(A_P(amr)^2 + A_V(amr)^2,
    A_P(hyd)^2 + A_V(hyd)^2)). Velocity residuals are projected on V_c /
    |V_c|, as the paper's.
  - *Eq. 31's sign (found by the test).* As printed, the residual is
    phi_c' + (r_c' - r_c) . grad phi_c - phi_c, which on a linear field is
    twice the difference, not zero, against Sec. 5.3.3's "the error in the
    linear profile is zero by definition". We take phi_c' - phi_c - (r_c' -
    r_c) . grad phi_c, c's reconstruction at c' against phi_c' (a typo, as
    Eq. 8's max for min). Caught by the quadratic-profile test, which checks
    the exact value sqrt(2/3) a h^2 / rho_c. With the printed sign Ao2 acts
    as a doubled Adiff: Sod-AMR refined more (at most 967 cells after a
    regrid, against 757) for an L1 of 3.53e-3 (3.65e-3 with the sign as
    read).
  - *Gradients (our choices where the paper is brief).* "amr": the remap's
    least-squares gradients (`remap::least_squares_gradients`, ghost images
    at walls, a velocity's images reflected) about the volume centroids.
    "hyd": the hydro's Green gradients from a first-order nodal solve at the
    regrid's state, as the second-order step builds them, about the node
    averages x_c, recomputed at the regrid (all values and gradients of one
    state). Neither is limited: the criterion measures the distance from a
    linear field, as Sec. 5.3.3's scaling argument (Ao2 / 4 per refinement
    of a quadratic profile) assumes. A limited gradient would make every
    smooth extremum look like a first-order error.
  - *Reference values (our choice).* The paper divides by max(phi_ref,
    phi_c) and gives no phi_ref. Density and pressure: phi_ref = 0, so the
    measure is relative to the cell's own value (both positive; a cold gas
    at P = 0 next to a pressure jump gives infinity, which refines, and a
    zero residual gives 0 whatever the scale). Velocity: phi_ref = a_c, the
    cell's sound speed, so a gas at rest is measured against its signal
    speed and no deck parameter is needed. A V_c near rest (at most 1e-2 of
    the largest |V_c'| over C(P(c)), the SP-V limiter's rule) has no
    direction, so the residual's norm replaces its projection there.
  - *Flags* (Eqs. 27-28, Sec. 6.1). A cell asks for refinement when mu > T
    and the flow moves around it (Eq. 27: max over C(P(c)) of |V| / a >
    1e-6). It and its node neighbors (the buffer) are refined if below
    lmax. A cell asking at lmax still buffers its neighbors (our reading: the
    buffer keeps a front inside the finest region). Any other cell with mu <
    eps_T T is coarsened if above level 0 (whole families only). One level
    per regrid.
  - *Initial adaptation (our choice, the open item of "v0.4 setups").* At t
    = 0 everything is at rest, so Eq. 27 refines nothing. The first regrid
    then comes after `stride` steps on the base mesh, and those steps are
    long (dt from the coarse cells): Sod-AMR's first 10 cover t = 0.04 of
    0.2, and Lagrangian cells keep the start-up error. So a criterion deck
    adapts at t = 0: the criterion on the initial state, every cell
    counted as moving, refinements only, the deck's initial state sampled
    exactly on each new mesh (nothing to remap yet), at most lmax times.
    The discontinuities and Sedov's spike start at the finest level. Found
    on the first Sod-AMR run: L1 9.21e-3 without it (2.6x the uniform
    run's), 3.65e-3 with it (1.03x). The paper does not say how its
    runs start. Its Sedov is refined to level 3 everywhere at t = 0.
  - *Sedov's spike* is now a line source along z (`deck_format.md`): the
    cells with a node on the line through `at`, at every z. On a one-layer
    slab these are the same cells, so the v0.3 decks are unchanged. On a
    forest refined in z at t = 0, every layer gets its share.
  - *The gate's instrumentation:* the driver sums mass, momentum, total
    energy and volume before and after every regrid that changes the mesh,
    and reports the largest relative changes and the most cells after a
    regrid in the summary line (`scripts/amr_gate.py` reads them).

- **Numerical failure policy** (Task 39, chosen by Luca on 2026-12-22, the
  recommended option): **a second-order step that fails is redone at
  first order** from the same state with the same dt. "Fails" means the
  step's numbers fail: a tangled cell, a negative internal energy, or a
  Newton failure, thrown as `lagrangian::NumericalFailure`, inside the step
  or, since Task 39c, in its result (below). Other errors in
  a step are not retried. A boundary law outside its domain (Kidder's
  pressure past t_focus) is a deck error, and a first-order step, which
  evaluates the law only at t^n, would hide it (caught by ctest's
  pressure-law test). Only what a step changes is saved before it (node positions,
  cell velocities and total energies), and the retry's result is checked
  at once (`cell_thermo`), so a retry that fails too fails the run there,
  with both errors. Each retry is logged with its step, time and the
  second-order error, and counted in the summary line ("N steps redone at
  first order", printed only when N > 0). Nothing else changes: a run that
  never fails is bit-identical, and a failure outside the step (a remap, a
  regrid, or the timestep controller after them) fails the run as before.
  - *Why it was needed:* Woodward-Colella in indirect Euler mode at the
    gate's settings (order-2 hydro, order-2 remap) died at the collision of
    the two blast waves (t = 0.026-0.027 of 0.038), on the uniform 125
    and 500 x 4 x 4 meshes and in both Euler-AMR runs. The second-order
    Lagrangian step cools the last cold cell between the converging fronts
    while compressing it (in one step its density rises 1.009 to 1.017
    while its internal energy falls 0.018 to 0.005), until the predictor
    leaves it negative. The remap barely touches it. The first-order nodal
    solve produces entropy and the second-order reconstruction does not
    guarantee it. The same deck in Lagrange mode passes the collision
    (why, not traced). CFL 0.1 fails the same way, so
    a smaller dt is no cure. Remap order 1, hydro order 1 and 250 x 2 x 2
    get through.
  - *Alternatives not taken:* report the gate item as failing and decide
    later; run Woodward-Colella's Euler items at remap order 1, against the
    gate's wording (fixed before any run). A per-cell fallback (not
    tried) would need the nodal solve redone around the cell, since the
    nodal velocities couple neighbors.
  - *Root cause, found after Task 39* (`NOTES.md`, "After Task 39: why
    Woodward-Colella fails in Euler mode"): the cold cell's velocity
    reconstruction overshoots its nodes, its corner pressures go negative,
    and the stage's entropy production drains it about 100x faster than
    the pdV work heats it. Luca (2026-12-23): fix it at the root, Task 39b
    (an entropy limiter); the retry stays as a safety net.
  - *A safety net since Task 39b:* the entropy limiter removes that cause,
    and no gated run needs the retry any more (`amr_gate.py` reports a run
    that does as a FAIL, not gated). Its test needed a new trigger:
    Woodward-Colella 125 unlimited at CFL 1.5, whose first two
    second-order steps fail in the predictor's state. Found while looking
    for one: the retry catches only a failure inside the step (the
    predictor's state, or Newton). A second-order step whose own result is
    tangled or has a negative internal energy is caught by the next step's
    timestep controller, outside the retry, and the run fails: every other
    candidate failed that way (Sod at CFL 1.93-2.55, LeBlanc at CFL 1.5,
    LeBlanc and Noh unlimited). Checking each step's result inside the
    retry would close that, for one more `cell_thermo` per step. Not done:
    beyond Task 39b. Luca (2026-12-23): close it before MPI, Task 39c.
  - *The step's own result, since Task 39c:* the second-order step's
    result goes through `cell_thermo` inside the retry, before any remap
    or regrid, and a failure there redoes the step at first order like
    one inside it (the same log line and count). The step's V_p and its
    entropy-limited cell-stages are kept only once its result passes.
    The check only reads the state, so a run where it never fires is
    bit-identical. In Lagrange mode without AMR the next step's timestep
    controller (or the final dump) ran the same check on the same state,
    so there it can only turn a failed run into a finished one: Sod at
    order 2 and CFL 1.93-2.55 now reaches t_end with step 1 redone (CFL 2
    is ctest's trigger). In Euler mode and with AMR a remap or a regrid
    came first: the remap throws on a tangled cell but checks no internal
    energy, so a negative one could have been remapped away unseen. It
    fires in no gated run: every `amr_gate.py` and `convergence.py` run
    is unchanged, bit for bit (`NOTES.md`, "Task 39c"). Cost: one more
    `cell_face_vectors` and `cell_thermo` per second-order step, +0.9% to
    +2.7% at one thread. Handing that thermo to the next step's
    controller (Lagrange mode only) would save it; not done.
  - The roadmap had listed this policy as an open gap, to be decided "when
    it's first hit". This covers the step only. Negative states from a
    remap or a regrid still fail the run (the remap's FCR and the AMR
    remap's positivity fallback guard those), and so does a first-order
    run's bad step, which has no retry to fall back to (the next step's
    timestep controller sees it).

- **v0.5 setups**, decided in Task 44 from paper Secs. 4 and 6.4 (Figs. 3
  and 27-29, read off the rendered pages), Georges' thesis Secs. 3.5-3.6
  and what v0.3/v0.4 verify. The four questions marked "Luca" were his
  choices on 2026-12-29, each the recommended option; the rest are ours.
  The gate is in `roadmap.md` ("v0.5 gate"), proposed here and agreed
  by Luca the same day.
  - *DoD item 2 (Luca).* "Guderley or Kidder verified in 3D on cylindrical
    geometry": the v0.3 problems on **4 z layers** of the radial cell
    size (thickness 4 dr), symmetry walls on z. A cylindrical flow is
    z-invariant, so in exact arithmetic the 3D run is the slab run: the
    same stencil values, zero net z-face terms, v_z = 0 by symmetry. What
    the layers add is what a slab one cell thick never exercises: nodes
    with no z wall (three node levels of them), whose v_z = 0 must come
    from the nodal solve, and stencils across z. So the check is that
    the 3D run gives the slab's gated numbers. **Kidder gated**
    (`decks/convergence/kidder_{10,20,40}` with 4 layers, the forest, both
    orders): every gated v0.3 number equal to the slab's to the digits
    `vv_catalog.md` prints, so v0.3's Kidder bounds hold in 3D.
    **Guderley reported** the same way, at 50 and 100 to t = 0.9 (on the
    structured mesh, for its axis, so on one rank). Why 4 layers: the v0.4
    finest slabs' count (Sod 200 x 4 x 4), enough for interior nodes;
    more would add cost and nothing else for a z-invariant flow.
  - *Genuinely 3D problems (Luca).* Beyond item 2 and the paper's Sedov:
    the thesis's **Kidder on the eighth shell** (Sec. 3.6), gated, the
    only smooth 3D check of order 2 and the one that meets the block
    junction (below); and the thesis's **Sedov on the cube** (Sec. 3.5),
    reported, the first 3D runs, on today's brick. Not in v0.5: a
    spherical Guderley (ExactPack has it, `geometry=3`), and Guderley on
    a three-block quarter disc of the forest (the 2D analogue of the
    eighth sphere, which would lift its axis off the structured mesh),
    both possible once the multi-block forest exists; neither scheduled.
  - *The symmetry checks, item 6's 3D counterparts (Luca).* v0.4's item 6
    (the z layers within 1e-11) is not gated in v0.5: SP-V amplifies
    round-off at a speed maximum (the uniform Sedov slab 2.5e-6, Task
    43, which closed the limiter question), and Kidder's outer ring and
    the gas behind Guderley's shock are speed maxima. What is gated is
    the outcome: the cylindrical 3D runs' gated numbers equal the slab's
    to their printed digits, which catches any growth to the
    discretization level. Reported: |v_z| over max |V| and the z layers'
    density spread, worst over the dumps, against 1e-11; and on the
    eighth sphere, shell and cube, the **permutation error**: those
    meshes map onto themselves under the six permutations of (x, y, z),
    so each cell is matched by centroid (to 1e-8 of the radius) with its
    images and the largest relative density difference is reported
    (cells without an image, after an AMR regrid, counted), with v0.3's
    spread over radial bins of one cell's width.
  - *Euler mode's FCR on a 3D flow (Luca).* Task 42's coefficients were
    made robust because one that moves with round-off is a risk in 3D.
    Checked twice, reported: the eighth sphere's Euler-AMR (below), gated
    only on conservation and no step redone, its FCR counters and
    permutation error reported beside Lagrange-AMR's; and the **cube
    Sedov at 40^3 in Euler mode** (remap order 2), whose mesh is exactly
    symmetric, so the remap is isolated from the AMR: its permutation
    error beside the Lagrangian 40^3's. An Euler error more than 10x the
    Lagrangian one opens a task, as Task 42 was.
  - *Sedov on the eighth sphere* (paper Sec. 6.4): gamma = 1.4, rho = 1,
    P = 1e-6, at rest, t = 1, r <= 1.2 (Fig. 29's axes). The paper's
    E0 = 0.851072 is the full sphere's: with it ExactPack's spherical
    Sedov (`Sedov(geometry=3)`) puts the shock at r = 1 at t = 1, peak
    density 6 (checked), so the eighth gets **E = 0.106384** (the thesis's
    eps0, Sec. 3.5), as internal energy in the cells with a node at the
    origin, split by mass (`energy_spike`'s rule, at a point). Symmetry
    walls on the planes x, y, z = 0; outflow on the sphere r = 1.2 (a
    curved boundary is only ever a pressure boundary), where the gas is
    at rest until after t = 1. Metrics: v0.3's, with r = |x_c| and the
    L1 over the domain's volume, `sum_c |rho_c - rho(r_c)| V_c` (not per
    unit length, so not comparable with the 2D tables); shock radius the
    densest cell's radius. Oracle: ExactPack's profile at t = 1, fine
    sampled with its jump, in `tests/oracle_data/` (as the cylindrical).
    Made in Task 46, `sedov_sphere.json`: sampled at ExactPack's own
    evaluation points (3001 on r in [0, 2.1]), because ExactPack evaluates
    on its grid and interpolates linearly to the points asked for, across
    the shock when a point falls between its last point behind it and its
    first ahead (the cylindrical oracle's sample at r = 1: 2.46 for ~6).
  - *The eighth-sphere mesh:* the paper's four mesh blocks (Fig. 3, left):
    a cube at the origin and three shell sectors on its outer faces,
    meeting along the ray x = y = z, where an edge has 3 cells, not 4
    (the "triple-point-like topological junction" of the paper's SP-V
    caveat, Sec. 2.3, and the thesis's Kidder "triple point"). Each sector
    is a radial stack of trees refined at t = 0 by layer, from level 0
    at the origin to level 3 outward (Fig. 27(a)), so cells stay near
    cubic, the nodes placed by the mapping (the forest's rule at t = 0).
    The mapping is ours, decided in the mesh task, under one constraint:
    the mesh maps onto itself under the six permutations of (x, y, z).
    Resolutions are named as the paper's, cells along a radius x cells
    per great circle: the AMR base **20 x 64** (level 3 is 8 cells per
    sector side, as the paper's), the uniform family **20 x 64, 40 x 128,
    80 x 256** (every level +1, +2; 80 x 256 is the paper's Lagrangian
    mesh). One layout with these counts, to be confirmed there: the cube
    one cell, sector layers at levels 0, 1, 2, 2, 3 (1 + 1 + 2 + 4 + 4 + 8
    = 20 cells along a radius), 1948 cells; 15,584 and 124,672 at 40 and
    80. The paper's text says "about 55 x 55 cells in the angular
    direction" at 256 per great circle: 3 sectors of 32 x 32 is 3072,
    about 55^2, consistent.
    *Done in Task 48* (`forest/layouts.hpp`, `eighth_sphere`,
    `eighth_shell`, `make_forest`): the layout confirmed, the cube [0,
    R/20]^3 one tree at level k and each sector a radial stack of 5 trees
    at k, k + 1, k + 2, k + 2, k + 3 (20 2^k cells along a radius). The
    mapping, by the radial coordinate s in base cells (the cube's face at
    s = 1): beyond s = 4 spherical shells r = s R / 20, the direction
    (1, tan(pi v / 4), tan(pi w / 4)) normalized in the sector's axes
    (equiangular); from the cube's face to the sphere s = 4, the straight
    line from the face's point to that sphere's at the same (v, w). Each
    sector's lattice x runs along its axis and y, z along the next two
    cyclically, so a cyclic permutation of space takes each sector to the
    next, and the one formula, symmetric in v and w, maps the nodes onto
    themselves under all six permutations, bit for bit. The shell: the
    three sectors, radii uniform, the same directions, n / 2^k x 2n / 2^k
    x 2n / 2^k trees per sector at level k (2^k the largest power of 2
    dividing n). Boundary tags in the slots of the box's sides: the planes
    x, y, z = 0 in x_min's, y_min's, z_min's, the outer sphere in x_max's,
    the shell's inner in y_max's.
    - *Spherical from s = 4, decided by Luca (2026-12-31)* over the
      draft's s = 8 and s = 2: the draft's blend bulged along the diagonal
      (10% at s = 4), and Sedov's order-2 L1 was 8-9% lower at 20 and 40
      with s = 4, the worst cell unchanged (edge ratio 0.425, in the layer
      s in [8, 12]); s = 2 was lower still (22-24%) but thinned the first
      layer to 0.27 a at the cube's corner (edge ratio 0.18) and cost 40%
      more steps at 40 x 128 (`NOTES.md`, "Task 48").
    - *Found on the way, for Task 50 (recorded, Luca 2026-12-31):* on
      every mapping tried, Sedov's order-2 L1 rises from 20 x 64 to 40 x
      128 and is above order 1's at 40 (0.093 against 0.075 with s = 4),
      which gate item 3 forbids: the axes' shock runs ahead (1.008 at 40)
      and the diagonal's behind (0.987). Not the junction: a shock driven
      out through the eighth shell stays spherical to 1e-4 at both
      orders. Something in the inner region (the cube block, the blend)
      at order 2; not resolved here (`NOTES.md`, "Task 48").
      *Luca (2026-12-31):* Task 49b investigates it before Task 50, after
      Task 49 (the shell has no cube); the gate is not changed in passing
      (`backlog.md`, "Task 49b"). *Done:* the spike's first stage dents
      the blast at both orders, order 1 damps the dent, order 2 does not;
      still above order 1 at 80 x 256 (`NOTES.md`, "Task 49b"). Luca
      (2026-12-31): item 3's two convergence conditions (the L1 falling,
      order 2 below order 1) are reported, not gated; without the limiter
      order 2 is above order 1 too, so a limiter task would not meet them.
  - *The deck format* (Task 48, `deck_format.md`): `mesh.layout`, `{"type":
    "eighth_sphere", "radius": R, "cells": n}` or `{"type":
    "eighth_shell", "r_inner": r0, "r_outer": r1, "cells": n}`, in place
    of the box and as `mesh`'s only key, always a forest; its sides named
    in `boundaries` as `x_min`, `y_min`, `z_min`, `outer` and (the shell)
    `inner`. A point energy spike only (no slab for a line source); no
    `amr` on a layout until Task 51 brings its relative maximum level;
    Kidder's profile on the shell came with Task 49.
  - *Sedov's runs on it:* the uniform family at both orders, gated on
    the shock within 0.05 of 1 at 80 x 256 (v0.3's convergence conditions
    reported since Task 49b). Lagrange-AMR on
    the base 20 x 64 with v0.4's parameters (Ao2 at T = 0.02, Adiff at
    0.05 reported, eps_T = 1/5, a 1-cell buffer, stride 10, second-order
    remap), each tree's **maximum level its initial level + 2**, coarsening
    allowed down to level 0 (Fig. 29's depth reaches 0 behind the shock).
    The + 2 is ours: the paper's lmax = 5 is that for its level-3 trees,
    where the shock is at late times; an absolute 5 would let the initial
    adaptation refine the cube and the inner layers, around the energy
    spike, 2-5 levels finer than the uniform 80 x 256, a smaller spike
    cell and a far smaller dt than the comparator's. Gated: the shock and
    L1 at most 1.2x the uniform 80 x 256's at order 2 (v0.4's factor).
    Euler-AMR with both criteria, reported (the paper's own under-resolves
    the shock at lmax 2, Fig. 29). The paper's pure Euler run (its tau =
    7.4 of the Lagrangian) is not run: its result is the under-resolved
    one the Euler-AMR runs already show, for ~8 h here.
  - *Kidder on the eighth shell* (thesis Sec. 3.6): r in [0.9, 1], the
    eighth sphere's three sectors without the cube (the thesis's "three
    identically deformed cubes"), gamma = **5/3** (gamma = 1 + 2/d, d = 3;
    "v0.3 test problems" above), thesis Eq. 3.10 at r = |x_c| with rho_inn
    = 1, rho_out = 2, P = rho^gamma, at rest; the pressure laws on the
    inner and outer spheres with P0 = 1 and 2^(5/3) = 3.174802, t_foc =
    0.254346 (Eq. 3.12; the thesis's 0.254345), exponent -5. Final time
    **tau_1 = (sqrt 3 / 2) t_foc = 0.220270** (the thesis prints 0.220263,
    which its own t_foc does not give), radii 0.45 and 0.5; tau_2 = 0.99
    t_foc = 0.251802 reported if it runs (where the thesis's jet forms).
    Symmetry walls on the three planes. Resolution n cells along a radius
    and 2n per sector side (4n along a quarter great circle, as v0.3's 4n
    over 90 degrees; the thesis's 10 x 40 read so) at **n = 10, 20, 40**:
    12 n^3 cells, 12,000 to 768,000. Gated with v0.3's Kidder bounds.
    *Run in Task 49:* all conditions met but order 2's entropy bound
    (0.150 at 40 against 1e-2), in a jet at the junction; the gate is
    left unchanged then. Task 49c traced the jet to the flow's own instability,
    seeded by the mesh at the junction (`NOTES.md`), no defect to
    fix. Decided by Luca (2027-01-02), the results known: the entropy bound
    is gated over the cells at least 10 degrees from x = y = z at t = 0 (94%
    of the mass), 0.0051 at 40; the maximum over all cells and the jet are
    reported.
  - *Sedov on the cube* (thesis Sec. 3.5): [0, 1.2]^3 on the brick, n^3
    at 20 and 40, both orders, and 40 in Euler mode; 80^3 once, in its
    task. E = 0.106384 in the origin cell, symmetry walls on all six
    sides, t = 1. Reported against the thesis: its SP limiter (and order
    1) showed node crossing along the axes and non-convex cells at 45
    degrees, which 2D EUCCLHYD does not. Measured in Task 44 (`NOTES.md`):
    at 20^3 both orders reach t = 1, the shock at 0.989 and 0.993.
  - *The multi-block forest.* The eighth sphere is not a brick: its blocks
    have different orientations, while today's forest finds every node by
    its lattice point in one lattice ("The forest behind Mesh"). So the
    forest generalizes to **blocks, each a brick of trees, glued
    conformally in any orientation**, a mapping and boundary tags per
    block side; nodes across blocks found through p4est's inter-tree
    transforms (face, edge, corner), including edges with 3 trees. A brick
    is one block, and its dumps stay bit-identical (the forest reference
    hashes): node and face numbering is first-reach order, which does not
    depend on how a node is found. The multi-block decks get their own
    reference hashes, written once when the eighth-sphere mesh task is
    done, never rewritten (*written in Task 48*:
    `tests/reference_dumps/blocks/hashes.json`, `benchmark.py --producer
    blocks`, Sedov on the eighth sphere at 20 x 64, both orders, and 40 x
    128 at order 2; the shell's Kidder decks are Task 49's, after it). AMR's node placement (Alg. 1, means of
    corners) is unchanged, so a refined cell on the sphere r = 1.2 has
    its new boundary nodes on chords (Sec. 5.1: those constraints "would
    not be met for ... spherical hexahedra"): volume conserved, the
    boundary faceted where refined, at rest in Sedov.
    *Done in Task 47* (`forest.hpp`, `forest::Block`). A block is a brick
    of trees with a name for each of its 8 corners; two blocks whose sides
    carry the same 4 names are glued there, in whatever orientation the
    names give (two sharing an edge's 2 names, or a corner's name, along
    that edge or at that corner), so the eighth sphere is its four blocks
    and seven names, as p4est's own coarse connectivities are. From the
    names the forest makes one vertex per point of every block's tree
    lattice, a point on a block's box named by its corner, its edge's ends
    and distance, or its side's corners (from the lowest) and distances,
    so the same point of two blocks is one vertex; then the tree-to-vertex
    lists and `p8est_connectivity_complete`. Each block's trees are
    numbered along the curve p4est's brick of its counts has, block after
    block, so the brick as one block has the brick's trees and, with the
    connectivity from `complete` (not `new_brick`), every forest
    reference dump stays bit-identical. Two checks the names alone allow:
    the sides two blocks share go round in opposite senses (the same
    sense is a mirror image, which p4est cannot glue), and p4est's
    transforms of each vertex on a shared part reach exactly the vertices
    its names do. *Lattice points:* each block keeps its own lattice (a
    brick's), the blocks' lattices side by side along x a tree apart, so
    `LatticePoint` stays three integers and a brick's are unchanged. A
    point on a side, edge or corner that another block shares is named by
    its lowest lattice point, found from a tree holding it through
    p4est's point transforms (`p8est_coordinates_transform_face`, `_edge`,
    `_corner`, after `p8est_find_*_transform`), from each tree reached in
    turn; that covers the 3 trees around the eighth sphere's junction
    edge, which p4est joins by faces. Nodes are found by that canonical
    point and placed by its block's mapping, so a node shared by blocks
    has one position on every rank. A face is found by its center's
    canonical point (no two faces share a center); a face is on the
    boundary when p4est has no tree across its tree face, tagged with its
    block side's tag. Across a block side, the coarser-neighbor test and
    an external face's owner (MPI) take the leaf across from
    `p8est_quadrant_face_neighbor_extra`, in its own tree and block, its
    side and node order its own. *AMR:* `amr::regrid` looks the points of
    a cell's 3 x 3 x 3 lattice up by their canonical points, and places a
    refined child's corners by its offset in its parent (both in their
    block's lattice) instead of subtracting node and cell lattice points,
    which on another block's side are in different lattices; its `spec`
    argument went (the new mesh's positions were never read). Every AMR
    dump of the old build reproduced (`NOTES.md`, "Task 47").
    - *Accepted by Luca (2026-12-30)* with the task as delivered:
      `amr::regrid` and `amr::repartition` without the deck's mesh spec;
      `p8est_connectivity_is_valid` not called (~n^2 on a brick of n
      trees, 1.3 s at 30^3), the mirror-image and transform checks in its
      place; a brick's construction 0.69 s at 40^3 (was 0.14), its
      `mesh()` ~5% slower.
  - *Cost on this machine* (`NOTES.md`, "Task 44"): a 3D step costs per
    cell what a slab's does (29.5 us serial and 18.6 at 4 threads at
    order 2 on the 40^3 cube, against 29.3 and 17.5 on the Sedov 120
    slab), ~3 KB of memory per cell; the cube's steps (340 at 20^3)
    scaled as 1/h. Estimates at 4 threads: Kidder in 3D ~10 min, Guderley
    in 3D ~2 h, the cube ~1 h (80^3 once ~5 h, 1.5 GB), the shell Kidder
    ~3.5 h (2.3 GB at 40), the uniform eighth sphere ~1.5 h, its four AMR
    runs ~3-6 h (2D's Sedov-AMR cost more than its uniform comparator,
    26.0 against 19.5 min, so this is the least certain). The acceptance
    ~12-15 h, beside v0.4's re-validation; measured again in each task.
  - *Known risks*, to report, not tune: the cube's node crossing along the
    axes (a run that fails is a finding); the junction, where the paper's
    SP-V "shows some limits" (Part II's spherical implosion, defects
    "amplified along a triple-point-like topological junction") and the
    thesis's shell Kidder grew a jet at order 1 by tau_2 and, with its SP
    limiter, inner-face oscillations at order 2 by tau_1 (our SP-V has
    Task 23d's boundary controls; if it fails the entropy bound, that is
    its own task and the gate is not loosened); Kidder's exponential
    growth of mesh defects at the outer face; Lagrange-AMR's coarsening,
    which the paper takes to level 0 with its disentangler where our
    guard may refuse (counted); SP-V's round-off amplification in 3D;
    Euler-AMR's under-resolution at lmax 2.

## Testing
- **Tier 1 — unit tests (Catch2):** one function/equation at a time, test
  written before or alongside implementation, never after.
- **Tier 2 — oracle regression tests:** exact solutions generated by
  ExactPack (`pip install git+https://github.com/lanl/ExactPack.git` — NOT on
  PyPI under `exactpack`) and the Kamm-Timmes Sedov solver, checked into
  `tests/oracle_data/`, regenerated via `scripts/gen_oracle_data.py`.
- **Tier 3 — parallel structural smoke tests:** deferred until v0.4's MPI
  task (no parallelism to smoke-test before then): the same decks on 1, 2
  and 4 ranks, dumps bit-identical to one rank ("v0.4 setups"). *Done in
  Task 40*, in the MPI build's ctest: every forest deck of `decks/`, cut
  to ~30 steps (the AMR decks regridding every 5), and the retry, the
  entropy limiter, threads with ranks, more ranks than cells and a
  failing run, through `mpiexec` (`test_driver.cpp`, "[ranks]"; a forest
  deck not in its table fails it); the `[mpi]` unit tests (each rank's
  mesh against the whole one, the halos, the sync layer) on 2, 3 and 4
  ranks; full runs by `benchmark.py --ranks` against the forest hashes.
- Deck format: `nlohmann::json`.

## Scope
- **Hydro operator only.** No multi-material remap or free ALE rezoning
  (Tier B), no radiation, no drive coupling, no burn physics for v1.0.
  Single-material remap is in, as part of AMR (v0.4, "v0.4 setups"). MPI is in scope
  since 2026-11-30 (through p4est, v0.4; was excluded). See `roadmap.md`
  for the explicit out-of-scope list and why.
- **Personal project**, not a First Light Fusion deliverable or publication
  target — no formal review process, but the engineering discipline here
  (atomic tasks, test-first, locked decisions) is deliberately as strict as
  if it were.
- Priority V&V tests beyond the reference paper's own suite: **Kidder ball**
  and **Guderley converging shock** — higher validation-relevance to
  cylindrical hybrid-ignition physics than Sod/triple-point.

## Reference material
- Colaïtis, Guisset & Breil, "A cell-centered AMR-ALE framework for 3D
  multi-material hydrodynamics, Part I" (SSRN preprint 5167115) — motivating
  paper; unpublished/non-peer-reviewed, DOE FES-funded. Cite properly in code
  comments where an equation is implemented directly from it.
- CINDER / `simple_model` (separate repo) — cross-validation anchor. Canonical
  target: 150 µg DT, 100 g/cm³, 40×40 µm cylinder, 10 µm gold sidewall.