# Roadmap & Definition of Done

## v1.0 Definition of Done
1. All hydro-operator V&V tests (`vv_catalog.md`) pass in 2D at 3+
   resolutions with documented convergence rates matching formal order,
   first and second order.
2. At least one test (Guderley or Kidder) also verified in 3D on cylindrical
   geometry specifically.
3. Lagrange-AMR and Euler-AMR both work in 2D, reproducing the reference
   paper's own Sod/Sedov/triple-point-adjacent results.
4. **Science demo:** CINDER's canonical 150 µg DT point design run as 2D
   cylindrical hydro-only — does the resolved trajectory diverge from
   CINDER's 0D assumption the way CINDER's own qualification report predicts
   it should? This is the actual point of the project; schedule it, don't
   let it happen "incidentally."
5. Checkpoint/restart exercised at least once for a real reason.
6. One command regenerates every V&V plot/table (`scripts/make_report.py`,
   since Task 25: v0.2, Taylor-Green and v0.3; extend it as tests land).

**v1.0 explicitly excludes:** multi-material remap and free ALE rezoning,
radiation, drive coupling, burn physics, any formal documentation/review
process. Single-material remap is in, as part of AMR (v0.4; Task 31,
`decisions.md`, "v0.4 setups").

## Milestones
| Version | Contains | Gate |
|---|---|---|
| v0.1 | First-order Lagrangian hydro (3D-native mesh, run as thin-slab/"2D" test setups), no AMR, no p4est | Sod/Noh/Saltzman pass at 1 resolution |
| v0.2 | + second-order (MUSCL/SP-V, paper Sec. 2.3) | Sod/Noh/Saltzman at 3 resolutions, second-order errors below first-order ones, rates documented; order ~2 on one smooth problem |
| v0.3 | + Sedov, Kidder, Guderley, LeBlanc (cylindrical, thin slab) | all pass, convergence documented; "pass" per problem below (proposed in Task 16, not yet agreed). **Met** (Task 25) |
| v0.3.5 | Performance on one machine: serial hot spots, OpenMP threads (no MPI, no p4est) | dumps bit-identical to Task 26's reference at 1, 2, 4 threads; speedup measured; Sedov 120 order 2 in ~15 min wall (below, agreed 2026-12-14). **Met** (Task 30); Sedov 120 19.5 min, the target missed, reason below |
| v0.4 | + p4est, single-material remap, Lagrange-AMR, Euler-AMR, thin-slab; MPI through p4est/libsc | Sod-AMR and Woodward-Colella-AMR parity with the paper, cylindrical Sedov-AMR, MPI runs bit-identical to one rank (below; proposed in Task 31, agreed by Luca 2026-12-20). Triple point left the gate (multi-material, Task 31). **Met** (Task 41); item 6 gated on Sod-AMR only (Luca, Tasks 40b, 40c) |
| v0.5 | + genuinely 3D problems, cylindrical geometry; the paper's spherical Sedov on an eighth sphere (Sec. 6.4); a multi-block forest | DoD item 2 (Kidder on 4 z layers, the slab's numbers), the thesis's Kidder on the eighth shell, the paper's Sedov on its eighth sphere uniform and in Lagrange-AMR (below; proposed in Task 44, agreed by Luca 2026-12-29) |
| v1.0 | + science demo, restart, report generation | DoD fully met |

## v0.3 gate (proposed in Task 16, awaiting Luca's agreement)
LeBlanc, Sedov, Kidder and Guderley (setups in `decisions.md`, "v0.3 test
problems") at 3 resolutions, both orders (SP-V), through
`scripts/convergence.py` (`make_report.py --expensive` runs it with the
figures). **Guderley's 3 resolutions** (worded in Task 25, after Luca's
2026-12-12 decision that its finest mesh is 100): 50, 100 and 200 at t =
0.6, of which 200 runs to t = 0.6 only; 50 and 100 at t = 0.9, so two
there. Items 2 and 3 apply at each time to the meshes that reach it; the
shock bound (item 4) is at 100.
1. Every run reaches its final time (Guderley 200's is t = 0.6).
2. The L1 density error falls with resolution at both orders, and the
   rates are documented. Rates <= 1 are expected on the three shocked
   problems; Kidder is smooth.
3. Order 2 has a smaller error than order 1 at every resolution.
4. At the finest resolution, both orders:
   - *LeBlanc*: shock position (the last crossing of rho = 2.5e-3) within
     0.1 of 7.975, on the meshes with [2.96, 3] refined x64 (base n =
     225/450/900; agreed with Luca 2026-11-26, Task 19b option (c)).
     **Met** (Task 19c): 8.006 (order 1) and 7.988 (order 2). The
     uniform 225/450/900 family is reported, not gated: it measured 8.383
     and 8.311 at 900 cells (Task 19), because a uniform mesh resolves the
     heavy gas at the contact only at ~10^4 cells (Task 19b).
   - *Sedov*: shock radius (radius of the densest cell) within 0.05 of 1.
     The symmetry spread is reported, not gated.
     **Met** (Task 22b): 0.992 (order 1) and 0.999 (order 2) at 120.
     Order 2 first failed with SP-V (Task 22); fixed by the SP-V
     direction rule for near-rest cells (`decisions.md`, "Limiter:
     SP-V"), not the MM limiter.
   - *Kidder*: inner and outer radii at tau_1 within 1% of 0.45 and 0.5,
     both orders; max |P / rho^gamma - 1| <= 1e-2 **at order 2**, order
     1's reported with its rate; the order-2 rate above the order-1 rate.
     (Reworded by Luca, 2026-11-30, after Task 23: the bound first applied
     to both orders. A first-order scheme's entropy error is O(h), which
     was knowable before any run, so 1e-2 at n = 40 was never reachable at
     order 1: a wording error, not a bound loosened to pass. Order 2's
     bound is unchanged.) Failed in Task 23b: the radii and the rates
     pass (0.44741 and 0.49919 at order 1, 0.44992 and 0.49994 at order
     2; rates 0.88 and 1.85), order 2 is below order 1 at every n, but
     order 2's entropy is 0.032 at 40 (order 1 0.090, rate 1), all in the
     inner ring. Task 23 had 0.108 and order 2 above order 1 at 10x40:
     SP-V cut the boundary cells to first order. Task 23b's boundary
     values fixed the outer ring and the symmetry, not the inner ring,
     where the first-order V_p lies on the wrong side of V_c
     (`vv_catalog.md`, "Kidder"). Unlimited order 2 meets every bound.
     The MM limiter (thesis Sec. 2.4, Task 23c; removed in Task 24b) fails too: entropy 0.033
     at 40, L1 rate 0.89, worse than SP-V (it drops the hoop strain, and
     the same boundary V_p zeroes its minmod in the inner ring). Next step
     open (Luca's decision, `backlog.md`, Task 23c). Decided 2026-12-02:
     the previous step's second-order V_p as SP-V's control at the inner
     face, probed at 0.0050 at 40, is Task 23d. **Met** (Task 23d): with
     the previous step's V_p next to the first-order one as SP-V's
     controls on every pressure face, order 2's entropy is 0.0050 at 40
     (0.0195, 0.0100, 0.0050 at 10/20/40; inner ring 0.0050, outer
     0.0039), radii 0.44994 and 0.49995 (order 1 0.44741 and 0.49919),
     rates 1.84 against 0.88, order 2 below order 1 at every n (2.4x,
     4.6x, 9.0x); order 1's entropy reported, 0.090 at 40 (rate 1).
   - *Guderley*: converging-shock radius at t = 0.6 within 0.02 of 0.2607;
     L1 on r <= 1 at t = 0.6 and t = 0.9. **Shock bound met** (Task 24) at
     the finest mesh, 100: 0.2623 (order 1) and 0.2584 (order 2); order 2
     below order 1 at 50 and 100 at both times (rates at 0.6: 0.89 and
     0.78). **Finest mesh 100, two resolutions** (Luca, 2026-12-12): the
     200 runs to t = 0.9 would take ~6 h and ~31 h of CPU; measured to t =
     0.6 only (shock 0.2617 and 0.2600, order 2 below order 1). The
     gate's "3 resolutions" is therefore two for Guderley, to word in
     Task 25. Setup corrected in Task 24: the oracle in
     Caramana-Whalen time (ExactPack returns Lazarus-time velocities), the
     outer boundary at r = 3 (`decisions.md`).

If SP-V cannot meet this on Sedov or Kidder, that is a finding that leads
to the MM limiter (thesis Sec. 2.4) as its own task. The gate is not
loosened to pass.

## v0.4 gate (proposed in Task 31, agreed by Luca 2026-12-20)
Setups, parameters and the reasons for them in `decisions.md` ("v0.4
setups"). Every AMR run: second-order hydro (SP-V), second-order remap,
Ao2 at T = 0.02 (Adiff at 0.05 reported), eps_T = 1/5, a 1-cell buffer,
regridding every 10 steps, lmax = 2 above the base mesh. Bounds are set
before any run, as for v0.3, and are not changed after seeing results.
The factors (1.2, 50%, 0.5) are this proposal's choices, not the
paper's: it reports curves, not bounds.
1. *Conservation:* in every AMR run, total mass, momentum and total
   energy are conserved to round-off (relative 1e-12) across every
   regrid, and the mesh volume is unchanged by every refinement and
   coarsening. Coarsenings the guard refuses are counted and reported.
2. *Sod-AMR* (Sec. 6.2), base 50 x 1 x 1, finest 200 x 4 x 4:
   - Lagrange-AMR: L1 density at most 1.2x the uniform 200 x 4 x 4
     Lagrangian run's, with at most 50% of its 3200 cells at every
     regrid.
   - Euler-AMR: L1 density at most 1.2x the uniform 200 x 4 x 4 indirect
     Euler run's (second-order remap), at most 50% of its cells.
   - Reported: the uniform Euler run's L1 above the Lagrangian one's
     (the paper's Fig. 19), the paper's RMS metric against its Fig. 20
     (~3.9% and ~4.9%), and the 10-step stride against no striding.
3. *Woodward-Colella* (Sec. 6.3), against our uniform 500 x 4 x 4
   Lagrangian run, a window 0.001 wide around its density spike
   excluded:
   - Parity: the reference's density spike within 0.005 of the paper's
     x = 0.764 (Fig. 23).
   - Lagrange-AMR (base 125 x 1 x 1): L1 at most 0.5x the uniform 125
     Lagrangian run's L1, at most 50% of 8000 cells at every regrid.
   - Euler-AMR: L1 below the uniform 125 indirect Euler run's (AMR
     helps). Its gap to Lagrange-AMR is reported (the paper: "much
     higher").
4. *Sedov-AMR* (cylindrical quarter plane, base 30 x 30 x 1, finest
   in-plane 120):
   - Lagrange-AMR: shock radius (densest cell) within 0.05 of 1, the
     v0.3 bound; L1 at most 1.2x v0.3's uniform 120 at order 2 (3.050e-2
     since Task 49d's mirror images in SP-V, Luca 2027-01-01; 1.930e-2
     before, and 1.896e-2 until Task 46b corrected the Sedov oracle).
     Reported: the diagonal symmetry, the cell count over time, the
     runtime against the uniform 120's 19.5 min.
   - Euler-AMR: reported, not gated (at lmax = 2 the paper's own
     under-resolves the shock, Fig. 29).
5. *The switch to the forest:* every v0.3 deck except Guderley runs on
   a uniform forest. The ctest decks agree with the hand-rolled mesh to
   1e-10 in density cell by cell (or the difference is traced to a
   discrete switch), and the gated v0.3 quantities agree to their
   printed digits, both orders. The hand-rolled mesh still reproduces
   Task 26's hashes after the CSR refactor.
6. *Thin slab on the forest:* in the AMR runs of items 2-4, v_z stays at
   round-off and the z layers of every refined column are equal to
   round-off. Gated on Sod-AMR in both modes, and on Woodward-Colella
   Euler-AMR since Task 42 fixed the remap's FCR, which parted its layers
   without AMR too; on Sedov-AMR (both modes) and Woodward-Colella-AMR in
   Lagrange mode reported, not gated (Luca, 2026-12-27, Tasks 40b and
   40c): on Sedov SP-V parts the layers without AMR too, and on
   Woodward-Colella the scheme at the spike (the uniform 500 x 4 x 4
   reaches 1.0e-11 by itself, reported beside it).
7. *Threads and ranks:* every forest dump bit-identical at 1, 2 and 4
   threads, from the build without OpenMP, and on 1, 2 and 4 MPI ranks
   (AMR runs included), against the forest reference hashes.

*Progress (Task 38):* items 1-4 in Lagrange mode **pass**
(`scripts/amr_gate.py`, `vv_catalog.md`, "Lagrange-AMR against the v0.4
gate"). Item 6 does not hold yet on those runs (|v_z| up to 3e-5), open for
Task 41 (`NOTES.md`, "Task 38"). *Task 39:* items 1-3 in Euler mode **pass**
(`vv_catalog.md`, "Euler-AMR against the v0.4 gate"). Woodward-Colella needs
the new numerical failure policy (one step per run redone at first order,
`decisions.md`). Item 6 is further off in Euler mode (z layers up to 3e-4
apart), still open for Task 41. *After Task 39:* the cause of that failure
is traced. *Task 39b:* fixed at the root by an entropy limiter in the
second-order stage (`decisions.md`, "Second-order extension"): items 1-4
still pass in both modes, and no run redoes a step any more. Item 6 is
Task 40b's (planned, Luca 2026-12-24), before the acceptance, with
"round-off" fixed at 1e-11: |v_z| <= 1e-11 of the largest |V|, and the
z layers of every column within 1e-11 in density, relative. *Task 40:*
item 7's ranks **hold**: every forest deck (ctest, cut short), the AMR
gate decks in both modes (Sedov's Euler run to t = 0.1) and the forest
benchmark decks give one rank's dumps, bit for bit, on 2 and 4 ranks, the
benchmark's against the forest reference hashes (`NOTES.md`, "Task 40"). Item 7 as a whole (threads, the
build without OpenMP, ranks, on the gate's runs) is checked in Task 41.
*Task 40b:* item 6 is gated in `amr_gate.py`. On Sod the regrid's AMR remap,
not the step, parted the layers (the remap's least squares through a
coarser cell, fixed: `decisions.md`, "Remap"), and item 6 holds on Sod-AMR
in both modes. It fails on Woodward-Colella-AMR and Sedov-AMR, for reasons
that show without AMR (SP-V's velocity factor at a speed maximum, the
remap's FCR in Euler mode, Woodward-Colella's own round-off at its spike);
the fixes found change other runs, so the stop condition is reached and the
decisions are Luca's (`backlog.md`, Task 40b). Items 1-4 still pass.
Sedov's cause went to *Task 40c* (Luca 2026-12-24): one factor per part of
the velocity gradient (along u and across it) keeps the uniform slab at
round-off but makes gated numbers worse (Saltzman, Sedov 120, Guderley,
Sedov-AMR), so its stop condition is reached: SP-V (Eq. 7) stays, and item
6 on Sedov is reported, not gated (Luca, 2026-12-27; `amr_gate.py`). So is
Woodward-Colella Euler-AMR's, the FCR's fix scheduled as Task 42 after the
acceptance, and Woodward-Colella-AMR's 1.7e-11 in Lagrange mode, beside
the uniform reference's 1.0e-11 (Luca, 2026-12-27). On Task 40b's kept
gate dumps the gate then passes, items 1-4 and 6 in both modes; Task 41
runs it on the final build (`backlog.md`, Tasks 40b, 40c and 42). After
the acceptance, *Task 43* took up SP-V's velocity factor again, for
accuracy at a speed maximum (the hoop strain it drops there), starting
from the split: a bound across V_c that keeps each corner's direction
held the slab at round-off and made Saltzman and Sedov 30-60 more
accurate, but Sedov 120 39% less, beyond its go/no-go. The split was
removed; Eq. 7 stays, and item 6 on Sedov stays reported.

**Met** (Task 41, on the final build, Task 40c's source; `NOTES.md`,
"Task 41"; `vv_catalog.md`, "v0.4 acceptance"): items 1-4 and 6 pass in
both modes (`amr_gate.py`), every gate dump bit-identical to Task 40b's
kept ones; item 5 holds (ctest's producer tests; the v0.2/v0.3 tables of
`make_report.py --expensive --fresh` equal, every number, its
convergence dumps bit-identical to Task 39c's; Task 26's hashes from the
hand-rolled mesh); item 7 holds: every dump bit-identical at 1, 2 and 4
threads, from the build without OpenMP and on 1, 2 and 4 ranks, the
benchmark's forest decks and the AMR gate's runs (Sedov-AMR cut to t =
0.1, Luca 2026-12-28, and in full once, at 4 threads). Sedov-AMR runs in
26.0 min at 4 threads against the uniform 120's 19.5. Item 6 stays
reported on Sedov and Woodward-Colella (Luca's decisions above), until
Tasks 42 and 43.

*Task 42* (after the acceptance; `backlog.md`, Task 42): the remap's FCR
made robust, two coefficients per face (`decisions.md`, "FCR"). Item 6 is
gated again on Woodward-Colella Euler-AMR, its z layers 2.4e-12 apart
(8.2e-6 before), and the gate passes in both modes on its build: every
Lagrange L1 to its printed digits, every Euler one a little lower (Sod
Euler-AMR 1.091x held, Woodward-Colella Euler-AMR 0.398x against a
uniform Euler run that drops too; `vv_catalog.md`). Item 6 stays reported
on Sedov, both modes, and on Woodward-Colella-AMR in Lagrange mode.

## v0.5 gate (proposed in Task 44, agreed by Luca 2026-12-29)
Setups, meshes and the reasons for them in `decisions.md` ("v0.5
setups"). Order 2 with SP-V, both orders where a family is run. Bounds
are set before any run and not changed after seeing results; the
factors (0.05, 1%, 1e-2, 1.2x) are v0.3's and v0.4's.
1. *DoD item 2, cylindrical in 3D:* Kidder at 10, 20 and 40, both
   orders, on 4 z layers of the radial cell size (the forest): every
   gated v0.3 Kidder number (the L1 and its rates, the radii, order 2's
   entropy) equal to the slab run's to the digits `vv_catalog.md`
   prints, so v0.3's Kidder bounds hold in 3D. Reported: Guderley at 50
   and 100 to t = 0.9 on 4 layers (the structured mesh, for its axis),
   compared the same way; for both, |v_z| over max |V| and the z layers'
   density spread, worst over the dumps, against v0.4's 1e-11 (SP-V
   amplifies round-off at a speed maximum, Task 43). **Met** (Task 45,
   `scripts/cylindrical_3d.py`; `vv_catalog.md`, "Cylindrical problems
   in 3D"): every gated Kidder number of the 4-layer runs equal to the
   slab's at its printed digits (within 4e-11 unrounded), `convergence.py`'s
   Kidder gate passing on them, item 6 within 1e-11 on every Kidder run
   (worst 9.6e-12 and 6.1e-12, at 40, order 2). Guderley equal at its
   printed digits but order 2 at 100 (L1 at 0.9 6.160e-2 against
   6.155e-2, 15431 steps against 15044; item 6 3.7e-5 and 1.8e-3, at 50
   5.2e-10), traced to SP-V's factor at a speed maximum, no defect in z.
2. *Kidder on the eighth shell* (thesis Sec. 3.6; gamma = 5/3, tau_1 =
   0.220270), at 10, 20 and 40 cells along a radius, both orders: every
   run reaches tau_1; the L1 density error falls with resolution and
   order 2's is below order 1's at every resolution; at 40, the inner
   and outer radii within 1% of 0.45 and 0.5 at both orders, order 2's
   max |P / rho^gamma - 1| <= 1e-2 over the cells at least 10 degrees
   from the junction x = y = z at t = 0 (94% of the mass; over all cells
   until Task 49c, reported since; Luca, 2027-01-02; order 1's reported
   with its rate),
   and order 2's rate above order 1's. Reported: the radial scatter
   (thesis Fig. 3.19), the cells along the junction x = y = z, tau_2 if
   it runs. If SP-V cannot meet this, that is a finding for its own
   task; the gate is not loosened. **Met since Task 49c's change of the
   entropy condition** (0.0051 at 40); not met as first worded (Task 49,
   `scripts/kidder_shell.py`; `vv_catalog.md`, "Kidder on the eighth
   shell"): order 2's entropy error at 40 is 0.150, in a jet at the
   junction's outer end that grows with resolution (0.017, 0.035, 0.150
   at 10, 20, 40). Every other condition holds. Task 49c (`NOTES.md`):
   the flow's own instability at the outer face, seeded by the mesh's
   truncation error at the junction; no defect found to fix; hence the
   condition away from the junction (chosen with the results known).
3. *Sedov on the eighth sphere* (paper Sec. 6.4; E = 0.106384, t = 1),
   uniform 20 x 64, 40 x 128 and 80 x 256 (cells along a radius x per
   great circle), both orders: every run reaches t = 1; at 80 x 256 the
   shock radius (the densest cell's) within 0.05 of 1 at both orders.
   Reported (gated until Task 49b; Luca, 2026-12-31): whether the L1
   falls with resolution and order 2's is below order 1's; the rates, the peak density against Fig. 29,
   the spread over radial bins, the permutation error (`decisions.md`),
   the junction.
   *Seen before its run* (Task 48, `NOTES.md`; the bounds unchanged): on
   every inner mapping tried, order 2's L1 rose from 20 x 64 to 40 x 128
   and was above order 1's at 40, the axes' shock ahead and the
   diagonal's behind; not the junction. *Investigated in Task 49b*
   (`NOTES.md`): at 80 x 256 order 2's L1 falls (0.0588) but is above
   order 1's (0.0467), with or without the limiter at 40; the spike's
   first stage dents the blast and order 2 does not damp it. Hence the
   two convergence conditions reported, not gated. Run in Task 50, after
   the limiter's wall fix (Task 49d, done 2027-01-01).
4. *Sedov-AMR on the eighth sphere*, base 20 x 64, each tree's maximum
   level its initial level + 2, v0.4's AMR parameters:
   - Lagrange-AMR (Ao2, T = 0.02): shock within 0.05 of 1; L1 at most
     1.2x the uniform 80 x 256's at order 2. Reported: Adiff (T = 0.05),
     the cell count over time, the runtime against the uniform run's
     (the paper's tau = 0.2), refused coarsenings, the permutation error.
   - Euler-AMR (Ao2 and Adiff): no step redone at first order. Reported:
     L1, shock and peak density (the paper's own under-resolves at lmax
     2, Fig. 29), the FCR's counters, the permutation error beside
     Lagrange-AMR's (more than 10x it opens a task, as Task 42).
5. *Conservation:* in every AMR run, total mass, momentum and total
   energy conserved to 1e-12 across every regrid, the mesh volume
   unchanged by every refinement and coarsening.
6. *Sedov on the cube* (thesis Sec. 3.5), reported: 20^3 and 40^3, both
   orders, and 40^3 in Euler mode (80^3 once, in its task): shock, L1,
   peak density, the axis rows against the diagonal (the thesis's node
   crossing), the permutation error, Euler's beside the Lagrangian one's
   (more than 10x opens a task). **Reported** (Task 46,
   `scripts/spherical_3d.py`; `vv_catalog.md`, "Sedov on the cube"):
   every run reaches t = 1, no step redone; the shock within 0.011 of 1
   (at 80^3, order 2, 0.9998, peak 5.97, the L1 rate 0.74 from 40);
   the diagonal's densest cell 0.001-0.024 behind the axes'; the
   permutation error at round-off (2e-14 to 1.2e-13), Euler's 5.4x the
   Lagrangian one's at 40^3, within 10x, so no task; the thesis's node
   crossing on the axes and non-convex cells at 45 degrees reproduced,
   in the same few cells around the origin cell at every resolution.
7. *The brick unchanged:* every brick forest dump bit-identical to the
   forest reference hashes, and the structured mesh's to Task 26's,
   after the multi-block forest. Checked when it landed (Task 47):
   forest 7 of 7, structured 8 of 8, the AMR decks' short runs
   byte-identical to the build before; again on the final build (Task
   52).
8. *Threads and ranks:* every new deck's dumps bit-identical at 1, 2
   and 4 threads, from the build without OpenMP, and on 1, 2 and 4 MPI
   ranks (forest decks), on short runs (long decks cut, Luca 2026-12-28);
   the multi-block decks against their own reference hashes, written
   once (Task 48: `tests/reference_dumps/blocks/hashes.json`, Sedov on
   the eighth sphere at 20 x 64, both orders, and 40 x 128 at order 2).

Cost on this machine, estimated from Task 44's measurement (a 3D step
costs per cell what a slab's does, ~3 KB per cell): items 1-6 ~12-15 h
of wall time at 4 threads, the eighth sphere's AMR runs the least
certain (`decisions.md`, "v0.5 setups").

## v0.3.5 and parallelism (decided by Luca, 2026-11-30)
Speed comes after the physics: not before v0.3 is accepted (Task 25).
Split in two so no work is thrown away when p4est replaces the
hand-rolled mesh (`decisions.md`, "Parallelism"):
- **v0.3.5, one machine:** serial hot spots first (the nodal solves are
  ~85% of a step, Task 18), then OpenMP threads. Gate (agreed with Luca,
  2026-12-14, Task 26), checked with `scripts/benchmark.py`:
  1. Every benchmark dump (the final ones and Guderley's intermediate
     ones) bit-identical to the Task 26 reference,
     `tests/reference_dumps/hashes.json` (SHA-256, written from the build
     at 5f52304, before any v0.3.5 change, and never rewritten), serially
     and with OpenMP at 1, 2 and 4 threads, and from the build without
     OpenMP. Sums keep a fixed order.
  2. The speedup of each change measured on the benchmark set and
     documented.
  3. Target: Sedov 120 at order 2 within ~15 min of **wall time** at the
     best of 1, 2 and 4 threads (90.6 min in Task 22b, so ~6x: ~3x from
     serial work and ~2x from threads on this 2-core machine), or the
     reason it is out of reach stated. **The target is not a constraint
     on the physics** (Luca, 2026-12-14: "if we need to extend the time
     to properly verify physics accuracy, so be it"): missing it does not
     fail the gate, and no change that alters results (a different
     Newton guess, tolerance, dt or resolution) is made to reach it.

  **Met** (Task 30, `NOTES.md`): (1) every benchmark dump bit-identical
  to the reference from the build without OpenMP and at 1, 2 and 4
  threads (Task 29, 3 repeats; Task 30, 1), and every dump of
  `make_report.py --expensive --fresh` (146 files) identical to the
  report from before v0.3.5, so the V&V tables and figures are unchanged;
  (2) speedups per change in `NOTES.md`, Tasks 27-29: the benchmark
  2.3-3.8x faster than the reference at the best thread count; (3)
  Sedov 120 at order 2 in **19.5 min** at 4 threads (24.7 at 2; 4.6x),
  not ~15: the threads gave what 2 cores and their hyperthreads give, the
  serial work 1.93x; the remaining cost
  is the Newton loop, kept operation for operation by bit-identity, and
  fewer iterations (a better guess) would change the results. The report's
  expensive set now takes 1 h 16 min (was ~2.5 h).
- **v0.4, MPI:** libsc built with MPI, `sync_ghosts`/`global_reduce` as
  the only MPI-aware layer, the Tier 3 parallel smoke tests. Gate adds:
  runs on several ranks match one rank (bit-identical where the
  reductions allow, else to a stated round-off bound). Tightened in
  Task 31 to bit-identical outright: the reductions are min and max
  only, and each node gathers in global cell order (`decisions.md`,
  "v0.4 setups", and the v0.4 gate above, item 7). *Done in Task 40*
  (`decisions.md`, "MPI ranks keep one rank's arithmetic").

## Known design gaps (not yet built, tracked so they aren't forgotten)
- **Second-order rollout** — done (Tasks 9-15 in `backlog.md`; v0.2 gate
  met, results in `vv_catalog.md`).
  The details the paper defers to Georges' thesis [30] were settled from
  the thesis in Task 9 (`decisions.md`, "Second-order extension"). The
  v0.2 gate was
  reworded (agreed 2026-10-25): rates on shocked problems are <= 1 for any
  scheme, so order 2 is shown on a smooth problem instead.
- **Debug/probe tooling** — done (`backlog.md` Task 17): `hydro_run
  --probe cell_id` and `--probe-node node_id` trace a cell's or node's full
  state at every step (`deck_format.md`, "Probes"). The reference paper's
  own authors needed exactly this to catch their triple-point oscillation bug.
- **Environment reproducibility** — `docs/SETUP.md` covers this incrementally;
  keep it current as new gotchas are hit (already has 4).
- **Checkpoint/restart schema** — deliberately minimal (CSV/JSON dump) until
  v1.0's DoD item 5 actually needs it; don't over-build early. It must
  carry the last step's nodal velocities (the timestep's volume criterion
  and, since Task 23d, SP-V's pressure-boundary controls), or a restarted
  run is not the uninterrupted one.
- **Units/normalization convention** — not yet decided against CINDER's;
  needs resolving before the v1.0 science demo, not before.
- **Numerical failure policy** — first hit in Task 39 (Woodward-Colella
  in Euler mode). Decided for the step: a second-order step that fails,
  inside it or (since Task 39c) in its own result, is redone at first
  order (`decisions.md`, "Numerical failure policy"), a safety net since
  Task 39b's entropy limiter. Still open: EOS out-of-domain and NaN
  propagation in general, and failures outside the step (remap, regrid).
  These still stop the run.
- **p4est Part II gap (rezoning/disentangling)** — NOT blocking v1.0 (Tier B
  is out of scope). Revisit only if/when a Tier B decision is made later.
  Lagrange-AMR's coarsening uses the disentangler in the paper (Sec.
  5.1.2); v0.4 refuses any coarsening that would tangle a cell instead
  (Task 31, "guarded coarsening").
  Author outreach (emailing Colaïtis/Guisset/Breil) still an open,
  low-urgency action item.

## Resolved gaps (kept here as history, not open items)
- **Mesh dimensionality** — the mesh module was initially built genuinely 2D
  (quad cells). Caught before the Lagrangian solver (Task 4, which needs the
  3D face-area-vector formula from paper Eq. 5) depended on it. Generalized
  to 3D-native hexahedral, `nz=1` as the default "2D" run mode — see
  `decisions.md`. No other module was affected since nothing downstream of
  mesh existed yet.