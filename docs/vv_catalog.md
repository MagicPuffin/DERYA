# V&V Test Catalog (Hydro Operator)

Oracle sources: **ExactPack** (`pip install git+https://github.com/lanl/ExactPack.git`)
and the **Kamm-Timmes Sedov solver** (their method, LA-UR-07-2849). Generate via
`scripts/gen_oracle_data.py`, one `CASES` entry per test, output to
`tests/oracle_data/<case>.json`.

## Already in the reference paper's suite (parity checkpoint)
| Test | Stresses | Status |
|---|---|---|
| Sod | shock/contact/rarefaction | v0.2: 3 resolutions, both orders (table below) |
| Noh | wall-heating, stagnation shock | planar, v0.2: 3 resolutions, both orders (table below) |
| Woodward-Colella blast wave | shock-shock interaction | v0.4 gate (Task 31): Lagrange-AMR and Euler-AMR against our uniform 500 x 4 x 4 run (no exact solution), setup in `decisions.md`, "v0.4 setups" |
| Sedov | spherical/cylindrical symmetry | cylindrical, v0.3 (Tasks 22-22b): both orders at 30/60/120, shock within 0.05 of 1, order 2 below order 1 (table below); on an AMR quarter plane in v0.4's gate (Task 31); spherical in v0.5 (Task 44): on the paper's eighth sphere uniform 20 x 64 to 80 x 256 and in Lagrange-AMR (gated) and Euler-AMR (reported), on the thesis's cube [0, 1.2]^3 (reported, Task 46: 20^3 to 80^3, the shock within 0.011 of 1, round-off symmetry under the permutations of x, y, z, the thesis's node crossing reproduced around the origin cell; section below) |
| Triple point | multi-material vortex | Tier B, defer: multi-material, and Euler-AMR only in the paper; out of v0.4's gate (Task 31, Luca 2026-12-20) |

## Additional standard tests (not in the paper)
| Test | Stresses | Priority |
|---|---|---|
| Saltzman piston | mesh-misalignment robustness | High — v0.2: 3 resolutions, both orders (table below) |
| Taylor-Green vortex (Dobrev et al.; Georges' thesis Sec. 3.2) | smooth convergence order, distorted cells; needs an energy source | Done (v0.2, Task 14) — order 2 unlimited: L1 pressure 5.98e-4 at 160×160, order 1.95 (thesis 1.94), within 25% of the thesis's Table 3.1(b); ctest 10-40, full table `scripts/taylor_green_convergence.py` |
| **Kidder ball** | no spurious entropy under isentropic compression | **High** — most relevant to FLARE's actual drive regime. Cylindrical shell, v0.3 (Task 23): runs at both orders to tau_1 and tau_2, radii within 0.6%/0.05%. **Gate met** (Task 23d): with the pressure boundaries' nodal values as SP-V's controls, the first-order V_p and the previous step's (Tasks 23b, 23d), order 2's entropy is 0.0050 at 40 (bound 1e-2), radii within 0.02%, rate 1.84, symmetric to round-off. The thesis's MM limiter (Task 23c, removed in Task 24b) failed (0.033, less accurate than SP-V) (section below). v0.5 (Task 44): on 4 z layers, gated on the slab's numbers (DoD item 2): **met** (Task 45), every number at its printed digits, within 4e-11 unrounded (section below); and the thesis's own spherical Kidder on the eighth shell (gamma = 5/3), gated with the v0.3 bounds: **met** (Tasks 49, 49c) with the entropy bound gated at least 10 degrees from the blocks' junction (0.0051 at 40); over all cells 0.150, in a jet there, reported (section below) |
| **Guderley converging shock** | converging-shock focusing, cylindrical symmetry | **High** — most relevant to cylindrical implosion geometry. Cylindrical, v0.3 (Task 24): from ExactPack's profile (rescaled to Caramana-Whalen time) on a polar quarter disc to r = 3; finest mesh 100 (Luca, 2026-12-12: 200 to t = 0.9 would take ~31 h of CPU), the shock within 0.004 of r_s(t) at 100 and 0.003 of the gate's 0.2607 at t = 0.6, order 2 below order 1 at 50 and 100; the MM limiter worse than SP-V and order 1, so removed (Task 24b; section below). v0.5 (Task 44): on 4 z layers at 50 and 100 to t = 0.9, reported against the slab's numbers (Task 45): equal at their printed digits but order 2 at 100, its L1 at 0.9 6.160e-2 against 6.155e-2 (SP-V's factor at a speed maximum, section below) |
| LeBlanc | severe density/pressure jump, Riemann robustness | v0.3 (Tasks 19-19c): gate met on the layered meshes (shock +0.013 at order 2, 900 base); the uniform meshes are reported (shock 0.3-0.4 ahead, start-up entropy) |
| Coggeshall (pure-hydro subset) | adiabatic self-similar compression | Low — Kidder covers similar ground |
| Gresho vortex | low-Mach vorticity preservation | Low for v1.0 |

## v0.2 convergence (Task 15)
L1 density error against the exact solution, `sum_c |rho_c - rho(x_c)| V_c / A`
(A the y-z cross-section), with the observed rate between resolutions, from
`python3 scripts/convergence.py --markdown` on `decks/convergence/` (n cells
along the flow: Sod n×2×2, Noh n×1×1, Saltzman n×n/10×1 skewed). Order 2
uses the SP-V limiter. The v0.2 gate (order 2 below order 1 at every
resolution) passes on all three. Saltzman's order-2 errors are Task 22b's
(the SP-V near-rest rule; `decisions.md`, "Limiter: SP-V"), up to 0.16%
from Task 15's 7.030e-02, 3.102e-02, 1.559e-02; Sod and Noh unchanged.
Re-run in Task 39b: every number unchanged, though the entropy limiter
(`decisions.md`, "Second-order extension") acts on Saltzman 100 and 200 at
order 2 (L1 2e-5 lower, relative; density by up to 1.2e-3 at 200, too
little to show in the figures, which were not redrawn; `NOTES.md`, "Task
39b"). Order 2 re-run in Task 49d (2027-01-01) with SP-V's mirror images
at symmetry walls (`decisions.md`, "Limiter: SP-V"), figures redrawn: Noh
31% better (was 3.098e-02, 1.562e-02, 7.914e-03), Saltzman within 1.5%
(was 7.041e-02, 3.104e-02, 1.557e-02), Sod the same.

| Problem | Cells | Order 1 L1 | rate | Order 2 L1 | rate |
|---|---|---|---|---|---|
| Sod | 50 | 2.809e-02 | | 1.241e-02 | |
| Sod | 100 | 1.909e-02 | 0.56 | 6.850e-03 | 0.86 |
| Sod | 200 | 1.236e-02 | 0.63 | 3.528e-03 | 0.96 |
| Noh | 50 | 3.899e-02 | | 2.129e-02 | |
| Noh | 100 | 1.941e-02 | 1.01 | 1.077e-02 | 0.98 |
| Noh | 200 | 9.624e-03 | 1.01 | 5.500e-03 | 0.97 |
| Saltzman | 50 | 9.090e-02 | | 6.940e-02 | |
| Saltzman | 100 | 4.535e-02 | 1.00 | 3.106e-02 | 1.16 |
| Saltzman | 200 | 2.190e-02 | 1.05 | 1.559e-02 | 0.99 |

![L1 density error against resolution](figures/convergence_v0.2.png)

Reading the rates: with shocks, every scheme converges at order <= 1 in L1,
and a contact at order m/(m+1) for a formal order m (~1/2 and ~2/3). So
second order shows as a smaller error constant: 3.5x smaller on Sod at 200
cells, where the contact and rarefaction dominate, but only 1.3-1.8x on Noh
and Saltzman, whose error is the shock's width and the wall-heating or
start-up error. Order ~2 itself is shown on the smooth Taylor-Green vortex
(above). Order 2 at 200 cells, optimized, alone: Sod 14 s, Noh 21 s;
Saltzman 200×20 took 8.5 min with 8 runs sharing the machine (3x its
first-order run there).

### Profiles at 200 cells
The computed cells over the exact solution, both orders, from
`scripts/plot_comparison.py` on the 200-cell decks
(`decks/convergence/*_200.json` with `scheme.order` set to 1 and 2;
regenerated with every other figure by `scripts/make_report.py`). Each
slab cell is one point, so a 2D spread shows as a band.

![Sod profiles](figures/profiles_sod_200.png)

Sod: order 2 is sharper at the rarefaction's ends and at the contact, the
error the rates above measure. Both orders overshoot eps right of the
contact (peaks 2.94 at order 1, 2.98 at order 2, exact 2.85), the start-up
error a Lagrangian scheme leaves at a contact.

![Noh profiles](figures/profiles_noh_200.png)

Noh: the plateau and the two-cell shock match the exact solution at both
orders. The error is the wall heating in the first cells (rho 2.5 in cell
1, peak 4.81 at order 2; eps 0.8), as in Task 15.

![Saltzman profiles](figures/profiles_saltzman_200.png)

Saltzman: the band is the 20 rows of the skewed mesh. Just behind the
shock some rows overshoot in pressure, up to 1.77 at order 1 and 1.56 at
order 2 (exact 4/3); behind that, both orders keep a spread of about ±5%
in x-velocity and a few percent in rho between rows.

### Taylor-Green (Task 14; figure Task 25)
Order 2 unlimited, pressure errors of Georges' thesis Eq. 3.7 at t = 0.5
and the observed orders, next to the thesis's Table 3.1(b); from
`make_report.py --expensive` (80 and 160 only with `--expensive`), or
`scripts/taylor_green_convergence.py --sizes 10 20 40 80 160`:

| Mesh | E_L1 | O_L1 | E_L2 | O_L2 | E_Linf | O_Linf | thesis E_L1 | thesis E_L2 | thesis E_Linf |
|---|---|---|---|---|---|---|---|---|---|
| 10x10 | 2.809e-02 |  | 3.978e-02 |  | 1.001e-01 |  | 3.72e-02 | 4.96e-02 | 1.17e-01 |
| 20x20 | 2.025e-02 | 0.47 | 2.280e-02 | 0.80 | 4.183e-02 | 1.26 | 2.11e-02 | 2.37e-02 | 4.64e-02 |
| 40x40 | 8.083e-03 | 1.33 | 9.435e-03 | 1.27 | 2.141e-02 | 0.97 | 8.29e-03 | 9.61e-03 | 1.99e-02 |
| 80x80 | 2.310e-03 | 1.81 | 2.762e-03 | 1.77 | 7.874e-03 | 1.44 | 2.39e-03 | 2.83e-03 | 7.46e-03 |
| 160x160 | 5.977e-04 | 1.95 | 7.227e-04 | 1.93 | 2.267e-03 | 1.80 | 6.21e-04 | 7.45e-04 | 2.19e-03 |

![Taylor-Green at 160 x 160: mesh, pressure and velocity](figures/profiles_taylor_green_160.png)

At 160 x 160 (`scripts/plot_taylor_green.py --size 160`): the order-2 mesh
at t = 0.5, each cell coloured by p - p exact (within 2.3e-3, largest in
the corner cells, squeezed by exp(-pi t)); and the cells within half a
cell of y = 1/2, whose exact p and v are flat in y there, against x.
Order 2 lies on the exact profiles; order 1 (L1 pressure 1.49e-2, 25x
order 2's) sits above the pressure minimum and short of |v| = 1 near the
walls, its dissipation. The cells are not one row: the vortex carries the
mesh round.

## v0.3 convergence (Task 25)
All four v0.3 families at both orders (order 2 with SP-V), from one
command: `python3 scripts/make_report.py --expensive` (it runs
`convergence.py`'s families, writes the tables to `build/report/report.md`
and redraws every figure in `docs/figures/`; ~2.5 h on this 2-core
machine before v0.3.5, the order-2 runs of Guderley 100 and Sedov 120
being ~2 h and ~1.5 h of CPU each; 1 h 16 min since, Task 30). n is each family's resolution: cells along x
(LeBlanc; the layered meshes' base n), per side (Sedov), in r (Kidder, n x
4n) or on r in [0, 2] (Guderley, 3n/2 x 2n/5 on [0, 3]). Every number
equals the one its task recorded (sections below), so nothing has moved
since Tasks 19c-24b. Re-run fresh on the v0.3.5 build (Task 30): every
deck and dump identical to these runs' (SHA-256, 146 files), so these
tables and the figures are unchanged by the speedups. Re-run in Task 39b:
every number unchanged. The entropy limiter acts at order 2 on Guderley
and Sedov, but only Guderley 100's dumps change (L1 at 0.6 3e-5 higher,
relative; density by up to 3e-3 at t = 0.9, too little to show in the
figures, which were not redrawn; `NOTES.md`, "Task 39b"). Sedov's rows
re-printed in Task 46b (2026-12-30) against its corrected oracle, 0-5.5%
higher than before (section "Sedov", below); its dumps byte-identical to
Task 41's. Order 2 re-run in Task 49d (2027-01-01) with SP-V's mirror
images at symmetry walls, figure redrawn: only Sedov moves (section
"Sedov"); LeBlanc, Kidder and Guderley keep every digit.

| Problem | n | Order 1 L1 | rate | Order 2 L1 | rate |
|---|---|---|---|---|---|
| LeBlanc, uniform (reported) | 225 | 8.864e-02 |  | 4.125e-02 |  |
| LeBlanc, uniform (reported) | 450 | 6.727e-02 | 0.40 | 3.177e-02 | 0.38 |
| LeBlanc, uniform (reported) | 900 | 4.527e-02 | 0.57 | 1.871e-02 | 0.76 |
| LeBlanc, refined layer | 225 | 7.234e-02 |  | 1.270e-02 |  |
| LeBlanc, refined layer | 450 | 4.437e-02 | 0.71 | 5.728e-03 | 1.15 |
| LeBlanc, refined layer | 900 | 2.659e-02 | 0.74 | 2.115e-03 | 1.44 |
| Sedov | 30 | 1.664e-01 |  | 7.526e-02 |  |
| Sedov | 60 | 1.161e-01 | 0.52 | 5.934e-02 | 0.34 |
| Sedov | 120 | 5.437e-02 | 1.09 | 3.050e-02 | 0.96 |
| Kidder | 10 | 6.780e-03 |  | 2.836e-03 |  |
| Kidder | 20 | 3.842e-03 | 0.82 | 8.276e-04 | 1.78 |
| Kidder | 40 | 2.090e-03 | 0.88 | 2.315e-04 | 1.84 |
| Guderley, t = 0.6 | 50 | 9.633e-02 |  | 8.511e-02 |  |
| Guderley, t = 0.6 | 100 | 5.208e-02 | 0.89 | 4.968e-02 | 0.78 |
| Guderley, t = 0.6 | 200 | 2.792e-02 | 0.90 | 2.573e-02 | 0.95 |
| Guderley, t = 0.9 | 50 | 1.828e-01 |  | 1.209e-01 |  |
| Guderley, t = 0.9 | 100 | 1.041e-01 | 0.81 | 6.155e-02 | 0.97 |

![L1 density error against resolution, v0.3](figures/convergence_v0.3.png)

**The v0.3 gate (`roadmap.md`) passes**, checked by the script on these
runs:
1. Every run reaches its final time (Guderley 200's is t = 0.6, as worded
   in Task 25: 200 to t = 0.9 would take ~31 h of CPU at order 2; ~6.3 h
   of wall time at 2 threads since v0.3.5, Task 30; skipped for now, Luca
   2026-12-20).
2. The error falls with resolution at both orders in every family, at
   both of Guderley's times. Rates on the gated shocked problems: order 1
   0.52-1.09, order 2 0.34-1.44, above 1 where the start-up error is gone
   (LeBlanc's layer) and the error is the waves' widths; Sedov 0.34 and
   0.96, its blast's start still in it; Kidder,
   smooth, 0.88 and 1.84 (finest pair).
3. Order 2 below order 1 at every resolution, by 1.05-12.6x: least on
   Guderley at t = 0.6 (1.05-1.13x; 1.5-1.7x at 0.9), most on LeBlanc's
   layer (5.7-12.6x); Sedov 1.8-2.2x, Kidder 2.4-9.0x.
4. At the finest resolution, both orders: LeBlanc's layered shock at 8.006
   and 7.988 (within 0.1 of 7.975); Sedov's at 0.992 and 1.000 (within
   0.05 of 1); Kidder's radii within 0.6% and 0.02%, order 2's entropy
   0.0050 (<= 1e-2), its rate 1.84 above 0.88; Guderley's shock at t =
   0.6 at 0.2623 and 0.2584 at 100 (within 0.02 of 0.2607; 0.2617 and
   0.2600 at 200).

Reported, not gated: the uniform LeBlanc meshes' shock (8.383 and 8.311
at 900, Task 19b) and Kidder's order-1 entropy (0.090 at 40, O(h)).

## LeBlanc (Task 19)
Planar shock tube, gamma = 5/3, (rho, eps) = (1, 0.1) for x < 3 and
(1e-3, 1e-7) beyond, walls at x = 0 and 9, t = 6 (`decisions.md`, "v0.3
test problems"; `decks/convergence/leblanc_<n>.json`, n×1×1 cubic cells).
Exact solution: contact at 6.731, shock at 7.975, rho 4e-3, u 0.622, eps
0.1933 between them. `convergence.py`'s Riemann solver and ExactPack's
(`tests/oracle_data/leblanc.json`) agree to 1.1e-11 in density
(`--check-oracles`). From `python3 scripts/convergence.py --problems leblanc
--markdown`; "shock" is the last crossing of rho = 2.5e-3:

| Problem | Cells | Order 1 L1 | rate | shock | Order 2 L1 | rate | shock |
|---|---|---|---|---|---|---|---|
| LeBlanc | 225 | 8.864e-02 | | 7.719 | 4.125e-02 | | 8.220 |
| LeBlanc | 450 | 6.727e-02 | 0.40 | 8.159 | 3.177e-02 | 0.38 | 8.369 |
| LeBlanc | 900 | 4.527e-02 | 0.57 | 8.383 | 1.871e-02 | 0.76 | 8.311 |
| LeBlanc | 1800 | 3.181e-02 | 0.51 | 8.398 | (not run) | | |

Uniform meshes, reported, not gated (Task 19b; the gate runs on the
layered meshes below): every run reaches t = 6, the error falls with
resolution at both orders and order 2 is below order 1 at every
resolution, but at 900 cells the shock is 0.41 (order 1) and 0.34 (order
2) ahead of 7.975, not within 0.1. The 1800-cell order-1 run (off the gate, 10.5 min) puts it at 8.398,
so the offset is not shrinking yet. Costs at 900 cells, optimized, alone:
order 1 ~2 min (7255 steps), order 2 ~7 min (6614 steps).

![LeBlanc profiles](figures/profiles_leblanc_900.png)

What goes wrong, measured, not tuned:
- *Too much push behind the contact.* The shocked gas moves too fast: u
  0.70 behind the shock at 450 cells, 0.67-0.69 at 900, 0.65-0.66 at 1800
  (order 1; exact 0.622), with P and eps above the exact plateau by the
  same margin. The plateau state converges, slowly; the shock position
  integrates the larger overdrive of earlier times, so it converges later. The heavy gas between the
  rarefaction's tail (x = 5.97) and the contact holds 0.041 of mass,
  one initial cell at 225 cells and ~4 at 900: those few cells cannot
  expand down to the exact pressure, and push the light gas harder than
  p* = 5.16e-4. Total energy is conserved to round-off; the shocked gas's
  excess energy is ~5e-4 at 450 cells, 0.2% of the 0.3 in the box, which
  is enough to move a gas 1000 times lighter.
- *Early lag.* At 225 cells the shock is behind the exact one until
  t ~ 4 (-0.41 at t = 2 at order 1), while it forms over a few cells; the
  overdrive then carries it past. At 450 and up the overdrive wins.
- *Not the timestep:* CFL 0.1 instead of 0.25 at 450 cells (order 1)
  moves the shock by 0.01.
- *Order 2* gets the plateau velocity closer (0.628-0.636 at 900) but its
  shock is still 0.34 ahead, and its plateau has a gradient (u rising
  towards the shock, eps falling), the overdrive of earlier times.
- *Contact eps overshoot*, the known one: eps peaks at 0.242 (order 1)
  and 0.225 (order 2) at 900 cells against 0.1933, and in the first light
  cells next to the contact density rises to ~9e-3 (exact 4e-3) with eps
  dropping, the start-up error at the contact.
- *Robustness, the risks of Task 16:* none hit. The cold gas keeps eps at
  its 1e-7 exactly (no negative eps, no floor needed), Newton converges in
  the 1e9 pressure ratio with the global flux scale, SP-V gives a flow
  that stays exactly 1D (transverse velocity < 1e-15), and the gas ahead
  of the shock is untouched beyond its precursor (0.30 ahead at 225 cells,
  order 1).

### Why the shock is ahead (Task 19b)
Not a defect: the scheme is right, the uniform mesh is too coarse where it
matters, a thin layer of heavy gas at the contact. From
`python3 scripts/leblanc_1d.py`, an independent 1D model of the order-1
step (same two-shock nodal solve, forward Euler, same dt controller; it
puts the shock where hydro_run does to 2e-4 at 225, 450 and 900 cells):

| Mesh (order 1, 1D model) | Cells | Shock | Error |
|---|---|---|---|
| uniform | 900 | 8.384 | +0.409 |
| uniform | 1800 | 8.398 | +0.424 |
| uniform | 3600 | 8.298 | +0.323 |
| uniform | 7200 | 8.186 | +0.211 |
| uniform | 14400 | 8.103 | +0.128 |
| light gas only refined, x16 (0.01 heavy cells) | 9900 | 8.397 | +0.422 |
| heavy gas only refined, x16 (0.01 light cells) | 5400 | 8.098 | +0.123 |
| 900, only [2.95, 3] refined x16 | 975 | 8.091 | +0.116 |
| 900, only [2.95, 3] refined x64 | 1215 | 8.010 | +0.035 |
| 900, only [2.95, 3] refined x256 | 2175 | 7.981 | +0.007 |
| 900, only [2.99, 3] refined x64 | 963 | 8.091 | +0.116 |

- *It converges, slowly.* On uniform meshes the error peaks near 1800
  cells and then falls (+0.13 at 14400 cells, rate 0.6-0.7); hydro_run's 225 to
  1800 are the start of that curve.
- *Only the heavy gas next to the contact matters.* Refining the light
  gas changes nothing; refining the heavy gas fixes it, and refining just
  [2.95, 3], the 0.05 of heavy gas that becomes the plateau between the
  rarefaction's tail and the contact (0.041 of mass), fixes it as well:
  +0.007 with that layer 256 times finer, on 2175 cells. [2.99, 3] alone
  is not enough.
- *Mechanism: start-up entropy.* At t = 0 the heavy gas faces almost a
  vacuum (a 1e9 pressure ratio). The first heavy cell expands against a
  face pressure far below its own, so it does less work than the
  isentrope would and keeps the difference as internal energy: its
  entropy P / rho^gamma ends 5.3 times the initial value at 900 cells, the
  next cells' 2.4 and 1.6 times (exact: 1, the rarefaction is
  isentropic). Those few cells are the whole heavy plateau at 900 cells,
  so at the plateau's density they hold too much pressure (6.2e-4 against
  p* = 5.16e-4) and push the light gas too hard. The damaged mass is a
  fixed number of cells, so it shrinks with the cell mass; once the
  plateau is many cells deep the contact pressure is right. With the
  layer refined 256 times, the plateau's entropy is within 2% of the
  initial value and the shock within 0.007.
- *Not the solver's approximation:* the exact Riemann solver at every
  interface (Lagrangian Godunov, `--solver exact`) is worse, +0.84 at 450
  cells and +0.60 at 1800, and converges the same way (+0.42, +0.26,
  +0.15 at 3600, 7200, 14400). Not the timestep either (CFL 0.1: 0.01).
- *Literature:* the same loss of shock-speed accuracy, blamed on the
  internal-energy overshoot at the contact, a start-up error of the
  wall-heating kind, is reported for Eulerian schemes too, which need
  ~2000 cells or explicit contact diffusion (Ramani, Reisner and
  Shkoller, arXiv:1806.08023, Sec. 5.4).

So the bound (0.1) is out of reach on uniform meshes until ~10^4 cells.
Decided with Luca (2026-11-26, Task 19b option (c)): the gate runs on
meshes with the heavy layer at the contact refined; the uniform family
stays, reported.

### Gated: a refined layer at the contact (Task 19c)
`decks/convergence/leblanc_layer_<n>.json`: the n-cell uniform mesh (slab
width 9/n) with [2.96, 3] refined 64 times, through `mesh.x_segments`:
288, 576 and 1152 cells for n = 225, 450, 900. [2.96, 3] rather than
19b's [2.95, 3], which does not fit the 225 mesh (cells 0.04); the 1D model
gives +0.051, +0.035, +0.031 with it (a wider layer, [2.92, 3], does worse
on the coarse bases: +0.127 at 225). hydro_run's order-1 runs match the
1D model exactly (same steps, shocks to 1e-4). From
`python3 scripts/convergence.py --problems leblanc_layer --markdown`:

| Base n | Cells | Order 1 L1 | rate | shock | Order 2 L1 | rate | shock |
|---|---|---|---|---|---|---|---|
| 225 | 288 | 7.234e-02 | | 8.026 | 1.270e-02 | | 7.996 |
| 450 | 576 | 4.437e-02 | 0.71 | 8.010 | 5.728e-03 | 1.15 | 7.996 |
| 900 | 1152 | 2.659e-02 | 0.74 | 8.006 | 2.115e-03 | 1.44 | 7.988 |

The gate (`roadmap.md`) **passes**: every run reaches t = 6, the error
falls at both orders, order 2 is below order 1 everywhere (5-13 times),
and at the 900 base the shock is +0.031 (order 1) and +0.013 (order 2)
from 7.975, within 0.1. Behind the shock at the 900 base: u 0.624-0.629
and 0.6232-0.6236 (exact 0.622), eps 0.193-0.197 and 0.1933-0.1941
(exact 0.1933), plateau rho 4.04e-3 and 4.01e-3. The eps spike at the
contact remains (peaks 0.299 at order 1, 0.241 at order 2, in the first
light cells): the light side's own start-up error, which no longer
reaches the shock. Order 2 converges faster than on the uniform meshes
(rates 1.15 and 1.44 against 0.38 and 0.76): with the start-up error
gone, the error is the waves' widths. Costs at the 900 base: order 1
6980 steps, order 2 7819 steps, ~13 min with 3 other runs sharing the
machine (est. ~10 min alone, above the order-1 1D model's 7600 steps);
the four other runs, 15 s to 3 min. No robustness problem: eps never
below the cold gas's 1e-7, flow 1D (|v_y| < 2e-15).

![LeBlanc profiles, refined layer](figures/profiles_leblanc_layer_900.png)

## Sedov, cylindrical (Task 22)
`decks/convergence/sedov_<n>.json`: the quarter plane [0, 1.2]^2, n x n
x 1 cubic cells (slab 1.2/n), walls on all sides, gamma = 1.4, rho = 1,
P = 1e-6 at rest, `initial.energy_spike` 0.246019 per unit length at the
origin (the corner cell). Exact: ExactPack `Sedov(geometry=2, eblast = 4 x
0.246019)` in `tests/oracle_data/sedov.json` (r in [0, 1.7] at
ExactPack's own 3001 evaluation points since Task 46b, shock at r =
1.0000005, rho 6 behind it). Metric: radial L1 per unit
length at the centroid radius; shock = the densest cell's radius; spread =
the largest max - min of density in a radial bin one cell wide, over the
bins behind the shock.

Both orders (`convergence.py --problems sedov`; order 2 with SP-V, the
near-rest rule of Task 22b, below, and since Task 49d the mirror images at
the walls):

| n | Order 1 L1 | rate | shock | peak rho | spread | steps | Order 2 L1 | rate | shock | peak rho | spread | steps |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 1.664e-01 | | 0.968 | 5.01 | 2.11 | 508 | 7.526e-02 | | 0.989 | 5.63 | 1.46 | 489 |
| 60 | 1.161e-01 | 0.52 | 0.981 | 5.45 | 1.91 | 1601 | 5.934e-02 | 0.34 | 0.995 | 6.00 | 1.30 | 1531 |
| 120 | 5.437e-02 | 1.09 | 0.992 | 5.70 | 0.91 | 5185 | 3.050e-02 | 0.96 | 1.000 | 6.18 | 1.08 | 4946 |

**Order 2 before Task 49d** (2027-01-01), without the mirror images: L1
1.101e-01, 5.027e-02, 1.930e-02 (rates 1.13, 1.38), steps 512, 1616, 5233.
So 30 is 32% better and **60 and 120 are 18% and 58% worse**. At 30 the
old limiter on the full plane [-1.2, 1.2]^2 gives the new quarter-plane L1
(7.5263e-02 both), not the old one. At 120 the extra error is the shock's
position: 0.06-0.22% further out at every angle, not at the walls. All of
it (at 30) comes from the corner cell at the origin, which the missing
images held at first order. The blast radius from the second moment of
mass, R_eff = (sum m r^2 - initial, over the exact one)^(1/4), at t = 1:

| n | order 1 | order 2, before | order 2, with the images |
|---|---|---|---|
| 30 | 1.0017 | 1.0018 | 1.0083 |
| 60 | 1.0020 | 1.0033 | 1.0058 |
| 120 | 1.0017 | 1.0028 | 1.0037 |

With the images the overshoot falls with n; before, a slow start hid part
of it (`NOTES.md`, "Task 49d"). It is the O(h) offset of a captured shock,
0.2-0.4 cells here; order 1 has it too, hidden by its dissipation behind
the shock (`NOTES.md`, "Task 49e"). Numbers below this table, and in the other
sections' comparisons of limiters, are from before Task 49d.

(Re-printed in Task 46b, 2026-12-30. Until then the L1 were against the
first `sedov.json`, asked every 0.001: ExactPack evaluates on its own
grid and interpolates to the points asked for, so its sample at r = 1
was interpolated across the shock, 2.46 for ~6 (found in Task 46). They
were 0-5.5% low: order 1 1.664e-01, 1.139e-01, 5.227e-02, order 2
1.043e-01, 4.842e-02, 1.896e-02, rates 0.55 and 1.12, 1.11 and 1.35.
The re-run's dumps are byte-identical to Task 41's, and shock, peak,
spread and steps, which don't use the oracle, are unchanged. No gate
verdict changes. Task 22 listed 1.161e-01 at 60, order 1, and 1.101e-01
at 30, order 2 (its throwaway check, below), put down until now to a
transcription slip and a mis-copy: they are the values against the
correct profile, to the digit. How is inferred, since Task 22's script
and its first draft of the oracle were never committed (`sedov.json` has
one commit): an oracle every 0.001 on [0, 1.2], the box's side, whose
ExactPack grid has a point at r = 1 just behind the shock, gives both on
these dumps, while ExactPack called at the centroids gives 1.153e-01 at
60.) Total energy conserved to round-off at both orders
(0.2460225960 per unit length: the spike plus the background's 3.6e-6),
v_z below 4e-16, mirror symmetry about the diagonal to 1.5e-12, the gas
ahead untouched. The shock is within 0.05 of 1 at every resolution and
both orders, and order 2 is below order 1 everywhere (2.2x, 2.0x,
1.8x; 1.5x, 2.3x, 2.8x before Task 49d): the v0.3 Sedov gate is met. The spread mixes in the
steep radial gradient across a bin next to the shock, so it is large
near the shock by construction; it falls with resolution. The steps grow
~3.2x per doubling, not 2x: dt is set by the hot cells at the origin.

**Cost.** Order 1: 7 s at 30, 3.2 min at 60 (sharing the machine), 32
min at 120 (Task 22; 9.3 h wall clock when rerun in Task 22b on the shared,
partly suspended desktop). Order 2: the 30 and 60 runs of both orders took
7.4 min together (4 parallel jobs); 120 90.6 min of CPU time (5233 steps; 9.0 h wall clock on the shared desktop, so the CPU time is the measure).
Both 120 runs are above the ~15 min budget; whether 120 stays the
finest Sedov mesh is open (`backlog.md`, Task 22b).

![Sedov profiles, both orders](figures/profiles_sedov_120.png)

(ExactPack's eps has a kink at r ~ 0.19, inside the near-vacuum core
where no cell is at t = 1; not used by the metric.) Georges' thesis
Figs. 3.13-3.15 are the *spherical* Sedov on 20^3 cells, not this
problem, so they are not overlaid.

### Order 2 with SP-V failed (Task 22), fixed in Task 22b
Before Task 22b, order 2 with SP-V stopped with a negative internal
energy in a cold cell just ahead of the shock: step 85 at n = 30 (t =
0.086, cell 156 at r = 0.34, near the diagonal), step 86 at 60, step 101
at 120. CFL 0.1 did not help (step 150, same cell). With `"limiter":
"none"` order 2 runs to t = 1 at n = 30 (L1 0.156, shock 0.992).

Cause (probed with `--probe 156`): ahead of the shock the cell carries a
precursor velocity of ~1e-7 (2e-7 of its neighbours' 0.4), pointing
almost tangentially (V_c ~ (-0.73, 0.68) at (0.26, 0.22)). SP-V limits the
velocity gradient only through its projection on u_c = V_c / |V_c|
(`decisions.md`, "Limiter: SP-V"), and the 1e-8 "negligible speed"
threshold of Task 13 (set for Sod's 1e-17 round-off) let this vector
through. The incoming radial gradient was then nearly unlimited in the
cell; its corner velocities overshot and the kinetic energy exceeded the
cell's total energy as the shock arrived.

Fix (Task 22b, option (a) of Task 22, decided by Luca 2026-11-26): V_c
counts as at rest at or below **1e-2** of the largest |V_c'| over
C(P(c)), and is then limited along the pressure gradient (radial here).
The threshold was read at run time in a throwaway build to measure the
band, Sedov 30 at order 2:

| threshold | 1e-8 | 1e-6 | 1e-5 | 1e-4 | 1e-3 | 1e-2 | 1e-1 | 3e-1 |
|---|---|---|---|---|---|---|---|---|
| result | fails, step 85 | fails, step 129 | 1.0429e-01 | 1.0429e-01 | 1.0429e-01 | 1.0429e-01 | 1.0429e-01 | 1.0432e-01 |

(L1 against the first oracle, 1.1007e-01 at 1e-2 against the corrected
one, Task 46b; shock 0.9807 and peak 5.650 throughout, cell densities
within 4e-4 of the 1e-2 run's.) Flat over four decades, so 1e-2 is not
tuned to the gate; one oracle for every threshold, so the band stands.
Task 22's throwaway check listed L1 1.101e-01 at 30 with the same shock,
peak and spread: the corrected value (above), where its 60 value,
4.842e-02, was against the first oracle. Effect on the v0.2 order-2
dumps: Noh and Taylor-Green byte-identical, Sod and LeBlanc layer 225 at
round-off, Saltzman changed in its shock cells (L1 within 0.16%; table
above, `decisions.md`).

## Kidder, cylindrical shell (Tasks 23, 23b, 23c, 23d)
`decks/convergence/kidder_<n>.json`: the quarter shell r in [0.9, 1],
theta in [0, 90], n x 4n x 1 polar cells (slab 0.1/n, the radial cell
size), gamma = 2, `initial.kidder` (thesis Eq. 3.10: rho 1 to 2, rho^(gamma-1)
linear in r^2, P = rho^gamma, at rest, sampled at each centroid's radius),
Kidder's pressure law on both surfaces (p0 = 1 and 4, t_foc = 0.217945),
walls on the planes; to tau_1 = 0.188746, h = 1/2 (setup and the gamma = 2
derivation: `decisions.md`, "v0.3 test problems"). Exact, in closed form
(`app::kidder_exact_density`, `convergence.py`'s `kidder_exact`): rho(r, t)
= h^-2 rho0(r / h). Metrics: radial L1 per unit length at the centroid
radius; inner and outer radius = mean radius of the nodes on each surface
(exact 0.45, 0.5); entropy = max_c |P_c / rho_c^2 - 1|; spread = the
largest max - min of density over one ring of cells.

`convergence.py --problems kidder` (order 2 with SP-V, its boundary
values (Task 23b) and the previous step's V_p among them (Task 23d)),
order 2 unlimited and with the MM limiter (`--limiter none`, `--limiter
mm`, not gated; MM removed in Task 24b, its rows kept as measured); the earlier SP-V rows for comparison (Task 23b: the
first-order boundary values only; Task 23: none):

| n | scheme | L1 | rate | inner | outer | entropy | ring spread | steps |
|---|---|---|---|---|---|---|---|---|
| 10 | order 1 | 6.780e-03 | | 0.43938 | 0.49651 | 0.360 | 9e-13 | 221 |
| 20 | order 1 | 3.842e-03 | 0.82 | 0.44478 | 0.49834 | 0.180 | 4e-12 | 450 |
| 40 | order 1 | 2.090e-03 | 0.88 | 0.44741 | 0.49919 | 0.090 | 1e-11 | 910 |
| 10 | order 2, SP-V | 2.836e-03 | | 0.44907 | 0.49913 | 0.0195 | 1e-12 | 227 |
| 20 | order 2, SP-V | 8.276e-04 | 1.78 | 0.44977 | 0.49978 | 0.0100 | 5e-12 | 456 |
| 40 | order 2, SP-V | 2.315e-04 | 1.84 | 0.44994 | 0.49995 | **0.0050** | 2e-11 | 915 |
| 10 | order 2, SP-V (Task 23b) | 3.407e-03 | | 0.44879 | 0.49912 | 0.112 | 1e-12 | 227 |
| 20 | order 2, SP-V (Task 23b) | 1.056e-03 | 1.69 | 0.44969 | 0.49978 | 0.061 | 5e-12 | 456 |
| 40 | order 2, SP-V (Task 23b) | 2.934e-04 | 1.85 | 0.44992 | 0.49994 | 0.032 | 2e-11 | 915 |
| 10 | order 2, SP-V (Task 23) | 1.082e-02 | | 0.44562 | 0.49783 | 0.434 | 1.5e-03 | 221 |
| 20 | order 2, SP-V (Task 23) | 3.345e-03 | 1.69 | 0.44897 | 0.49950 | 0.217 | 0.24 | 450 |
| 40 | order 2, SP-V (Task 23) | 9.561e-04 | 1.81 | 0.44977 | 0.49988 | 0.108 | 0.18 | 910 |
| 10 | order 2, none | 2.835e-03 | | 0.44928 | 0.49923 | 0.017 | 1e-12 | 227 |
| 20 | order 2, none | 8.043e-04 | 1.82 | 0.44983 | 0.49981 | 0.0085 | 5e-12 | 456 |
| 40 | order 2, none | 2.176e-04 | 1.89 | 0.44996 | 0.49995 | 0.0042 | 2e-11 | 915 |
| 10 | order 2, MM | 6.284e-03 | | 0.44916 | 0.50063 | 0.132 | 8.6e-03 | 227 |
| 20 | order 2, MM | 3.708e-03 | 0.76 | 0.44994 | 0.50056 | 0.066 | 2.9e-03 | 457 |
| 40 | order 2, MM | 1.997e-03 | 0.89 | 0.45006 | 0.50035 | 0.033 | 1.0e-03 | 916 |

Mass is exact, v_z zero. Every run reaches tau_1; none shows a jet or a
tangled cell (no triple point on a polar mesh, as expected in Task 16).
Cost, alone: 1.2 s (order 1) and 4.5 s (order 2) at 10; at 40, 112 s and
5 min with 6 runs sharing the machine. All within the budget.

**The v0.3 gate passes on Kidder** since Task 23d (`roadmap.md`): the
radii (1%), the rates (1.84 above 0.88), order 2 below order 1 (2.4x,
4.6x, 9.0x) and order 2's entropy, 0.0050 at 40 (`convergence.py
--problems kidder`: PASS). It failed until Task 23c, on the entropy; the
history, kept for what each step showed:
- *entropy at order 1* (reported, not gated): 0.090 at 40. Order 1 makes
  entropy in every cell (eta >= 1 everywhere), falling at rate 1 (0.36,
  0.18, 0.09): the first-order scheme's dissipation, not a defect. It
  would reach 1e-2 at n ~ 360;
- *entropy at order 2 with SP-V:* 0.032 at 40 (0.112, 0.061, 0.032), all
  of it in the inner ring: the next ring is at 1.8e-4, the outer ring at
  3.9e-3, mid-shell 1e-4. The inner and outer rings are where the
  limiting happens. C(P(c)) has no ghost cells, P rises with r and |V| =
  |h'/h| r too, so a cell on a curved pressure boundary is the extremum
  of its own neighbourhood; Barth-Jespersen (Eq. 8) gave it chi = 0, first
  order (Task 23: entropy 0.108 at 40, order 2 above order 1 at 10, and
  the switching broke the inner ring's mirror symmetry, spread 0.24 at
  20; the thesis's "oscillations at the inner face" with its SP limiter,
  Fig. 3.18b). With the boundary nodes' first-order values as controls
  (Task 23b; `decisions.md`, "Limiter: SP-V"), the outer ring is no
  longer limited and both rings are symmetric to round-off. The inner
  ring's velocity still is: chi_V ~ 0.12 from start to tau_1 (chi_P 0.66
  to 0.98; probed at 10 in a throwaway build). There, the first-order V_p
  has V_p . n = V_c . n + (P_c - P*) / Z, so the surface moves inward
  faster than V_c, while the exact |V| is smallest at the inner face: the
  boundary control lies on the wrong side of V_c and adds no room. The
  only room left is the neighbours' projection on u_c (cos of the cell
  angle, 7.7e-4 of |V_c| against an extrapolation of 5.6e-3, so chi ~
  0.14). At the outer face the same first-order error has the right
  sign. Option (a) cannot fix the inner face: the MM limiter (thesis Sec.
  2.4) was next, as decided;
- *unlimited order 2 meets every Kidder bound:* entropy 0.0085 and 0.0042
  at 20 and 40, radii within 0.01%, L1 rate 1.89, 1.06x below SP-V at 40
  (1.35x before Task 23d, 4.4x before Task 23b);
- *the MM limiter (Task 23c) fails too, and is worse than SP-V:* entropy
  0.132, 0.066, **0.033** (SP-V 0.032), L1 rate 0.89 (SP-V 1.85, order 1
  0.88), L1 6.8x SP-V's at 40, and the rings are no longer uniform
  (spread 1.0e-3 at 40, mirror symmetry still 3e-13: mesh printing, as
  the thesis says of its Fig. 3.19). Two causes, each found with a
  throwaway build at 10 x 40. (i) Everywhere: Eq. 2.38 keeps only the xi
  xi part of the velocity gradient. Kidder's V = (h'/h) r has gradient
  (h'/h) I, so the hoop half (e_theta e_theta) is dropped in every cell;
  entropy appears in every ring at rate ~1 (inner / next / mid / outer
  ring at 40: 0.033 / 0.012 / 0.012 / 0.011). MM on P with SP-V on V
  leaves the next ring at 0.003 (MM on V alone: 0.051); MM plus the cell
  gradient's part across xi (not the thesis) gives 0.0012. (ii) The
  inner ring: the dual cells of the inner-face nodes take the first-order
  V_p as boundary values, the same V_p that defeated SP-V. Their
  projected gradient is +12 against the interior nodes' -0.2, so minmod
  is 0 there at every step and the inner ring is first order (0.13 at 10
  in every variant above, 0.076 with the hoop part restored). Even with
  the inner ring fixed, (i) alone leaves 0.012 at 40, above 1e-2.

Decided (Luca, 2026-11-30): SP-V gets the boundary values as controls
(Task 23b), the MM limiter only if that fails; the entropy bound applies
at order 2 only, since order 1's O(h) error made 1e-2 unreachable at 40
by construction (`roadmap.md`). Order 2's bound is not loosened. After Task
23b's report (Luca, 2026-11-30): keep the boundary values (Kidder better
on every metric, every other run byte-identical) and take the inner
ring's entropy to the MM limiter. Task 23c built it as the thesis
describes; it does not pass (above). Checked next (Task 23c, throwaway
builds): SP-V with the inner face's V_p controls replaced by the exact
velocity gives entropy 0.0058 at 40, and by the previous step's mean
second-order V_p 0.0050 (L1 2.315e-4, rings symmetric to 2e-11), so the
boundary data is the whole story. Making that rule permanent is Task 23d
(Luca, 2026-12-02).

*Task 23d:* SP-V's velocity controls at the nodes of every Pressure face
are the first-order V_p and the previous step's mean V_p, both
(`decisions.md`, "Limiter: SP-V", with the variants measured: the
previous V_p *instead of* the first-order one on every Pressure face
fails, 0.0124 at 40, because at the outer face it is the tighter
control). The numbers equal the inner-face probe's to every printed
digit. At 40 the entropy per ring is 0.0050 inner, 1.4e-4 next, 1.2e-4
mid-shell, 0.0039 outer; each falls at rate 1 with n (inner 0.019, 0.010,
0.0050), so the boundary rings are still where the limiter acts, now at
the bound's half instead of 3x it. The rings are uniform to 2e-11 and
mirror-symmetric to 1e-11. Every other problem has no Pressure boundary:
Sod 200, Noh 200 and Sedov 30 at order 2 are byte-identical to Task 23c's
dumps.

At tau_2 = 0.99 t_foc (h = 0.141, radii 0.12696 and 0.14107; reported,
not gated), every run at 10 and 20 gets there: entropy 0.97/0.45 (order
1), 0.058/0.030 (SP-V; 0.42/0.22 in Task 23b, 1.19/0.53 in Task 23),
0.048/0.024 (unlimited); inner radius 0.12085/0.12411, 0.12580/0.12667
(Task 23b 0.12557/0.12661, Task 23 0.12378/0.12624), 0.12601/0.12673; L1
2.31e-2/1.37e-2, 1.030e-2/2.66e-3 (Task 23b 1.11e-2/3.30e-3, Task 23
2.53e-2/7.49e-3), 9.81e-3/2.58e-3.

![Kidder, 10 x 40: density at tau_1 and the radii against time](figures/profiles_kidder_10.png)

At 10 x 40, the thesis's mesh (`scripts/plot_kidder.py --unlimited`):
order 1 lags the exact radii and sits below the density; SP-V lies under
the unlimited points everywhere, the inner ring included (r = 0.4515:
4.14, unlimited 4.21, exact 4.12; 3.94 in Task 23b, 3.45 in Task 23);
unlimited is on the curve. The
thesis's figures are the spherical 3D problem (gamma = 5/3), so not
overlaid.

## Guderley, cylindrical converging shock (Task 24)
`decks/convergence/guderley_<n>.json`: the quarter disc r in [0, 3], polar,
3n/2 x 2n/5 x 1 cells (n on [0, 2], the decided cell size dr = 2/n; slab
dr), the axis cells triangular prisms, walls on the planes, outflow at r =
3, gamma = 1.4. Initial state and exact solution:
`tests/oracle_data/guderley.json`, ExactPack `Guderley(geometry=2)`
**rescaled to Caramana-Whalen time** (ExactPack returns u and P in Lazarus
time while taking t in Caramana-Whalen time; `decisions.md`, "v0.3 test
problems"): at t = 0 a cold gas at rest (rho 1) inside a converging shock
at r = 1 (rho 6, u -0.928, P 1.034 behind it), sampled at each centroid's
radius (`initial.radial_profile`); the shock reaches the axis at t_c =
0.750024, r_s(t) = (1 - t / t_c)^(1 / 1.197141). One run to t = 0.9 per mesh
and order, dumping every 0.1 up to 0.7. Metrics: radial L1 per unit length
on r <= 1 at t = 0.6 (converging shock at 0.2607) and t = 0.9 (reflected
shock at 0.1098); shock radius = per ray, the first crossing of rho = 3.5
going out from the axis, mean over the rays; symmetry = the density
spread over a ring (radial bins mix rings: they compress by up to 75).

Both orders (order 2 with SP-V); n is the cell count on [0, 2] (the mesh
3n/2 x 2n/5), shock = the converging shock's radius at t = 0.6 (exact
0.26072), trajectory = its largest distance from r_s(t) at t = 0.1, ...,
0.6:

| n | Order 1 L1 at 0.6 | rate | L1 at 0.9 | rate | shock | trajectory | steps | Order 2 L1 at 0.6 | rate | L1 at 0.9 | rate | shock | trajectory | steps |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 50 | 9.633e-02 | | 1.828e-01 | | 0.2617 | 0.0064 | 3519 | 8.511e-02 | | 1.209e-01 | | 0.2556 | 0.0075 | 3872 |
| 100 | 5.208e-02 | 0.89 | 1.041e-01 | 0.81 | 0.2623 | 0.0035 | 14061 | 4.968e-02 | 0.78 | 6.155e-02 | 0.97 | 0.2584 | 0.0032 | 14831 |
| 200 | 2.792e-02 | 0.90 | not run | | 0.2617 | 0.0015 | 767 (to 0.6) | 2.573e-02 | 0.95 | not run | | 0.2600 | 0.0018 | 1155 (to 0.6) |

(The trajectory column is over t = 0.1-0.6; `convergence.py` and
`make_report.py` report it over 0.1-0.7, where order 1 is furthest off:
0.0080 and 0.0043 at 50 and 100, order 2 unchanged. Not gated.)

**The finest Guderley mesh is 100** (Luca, 2026-12-12): the 200 runs to
t = 0.9 would take ~6 h (order 1) and ~31 h (order 2) of CPU (below), and
were stopped after ~2 h each. Their t = 0.6 states (dumps on the way to
0.9, bit for bit a run to 0.6) are kept as the 200 row, for the rates at
0.6. Since Task 25 the family in `convergence.py` is 50, 100 and 200, 200
run to t = 0.6 only (~8 and ~46 min of CPU), and the gate reads three
resolutions at t = 0.6 and two at t = 0.9 (`roadmap.md`). At t = 0.6
the shock is within 0.002 of exact at every mesh at order 1 and within
0.006 at order 2; the gate asks 0.02 at the finest, met at 100 (0.2623
and 0.2584) and at 200 too (0.2617, 0.2600). Order 2 is below order 1 at every resolution, at both times
where measured (1.13x, 1.05x, 1.09x at 0.6; 1.51x, 1.69x at 0.9). The
rates are below 1, as for every shocked problem. The rings are uniform to
1e-11 at t = 0.6 at every mesh and order; at 0.9 order 1 to 3e-11, order 2
not until Task 49d (2.3-3.2, the axis cells, below): with SP-V's mirror
images at the walls they are to 1.1e-11 at 50 and 6.1e-8 at 100 (`NOTES.md`, "Task 49d"; steps 3872 and
14831, were 3930 and 15044).

**MM next to SP-V** (the Task 23c decision: MM stays opt-in until
Guderley reports it, removed if it is not better there). Order 2 with
`"limiter": "mm"`: L1 at 0.6 1.285e-01 (50) and 7.875e-02 (100), above
SP-V (8.511e-02, 4.968e-02) **and above order 1** (9.633e-02, 5.208e-02);
at 0.9 at 50 1.805e-01 (SP-V 1.209e-01, order 1 1.828e-01), peak 67.7
(SP-V 73.6). The shock at 0.6 is 0.2562 and 0.2608, the trajectory within
0.0062 and 0.0037, but the rings are not uniform (spread 0.79 and 0.45 at
0.6, 14.6 at 0.9 at 50; SP-V 1e-12 before the collapse). MM is not better
than SP-V here either: by the decision it was removed (Task 24b; these
numbers are from the Task 24 build). CPU: 8.1 min at 50 to 0.9, 4.9 min at 100 to 0.6.

The outer boundary was planned at r = 2. In the run's time a disturbance
from there reaches r ~ 0.95 by t = 0.9 (the plan's estimate used
ExactPack's Lazarus velocities): at 50, order 1, r = 2 against r = 3
changes the density on r <= 1 by 3e-5 at t = 0.6 but by up to 5e-3 near r
= 0.9 at t = 0.9, the L1 at 0.9 by 10% (0.2010 against 0.1828); r = 3
against r = 4 by 5e-11. Hence r = 3.

**Findings.** The shock follows r_s(t) closely before the collapse; the
rays agree to 1e-15 and the rings stay uniform to 1e-11 at both orders up
to t = 0.7, and at order 1 to 0.9. *Start-up error:* the two rings that
start next to the shock at r = 1 keep a density deficit for the whole run
(at 50, order 1: 7.6 and 6.6 against 9.3 and 9.4 at t = 0.6, the dip at r
~ 0.4 in the figure; at t = 0.9 near r = 0.13), the sharp initial shock's
entropy error, as Noh's wall heating; it shrinks in mass with the mesh.
Away from them the density behind the shock at t = 0.6 is within 1% of
exact at 50 (r in [0.45, 1], both orders). *The axis after the
reflection, order 2 only, until Task 49d* (the missing mirror images; gone
with them)*:* the axis prisms vary smoothly from the walls
to the diagonal (ring 0 at 50: 41.2 on the walls to 38.0 at 45 degrees,
8%; ring 1 0.8%, the rest below 0.1%), mirror symmetric to 2e-12; it is
the backlog's "degenerate axis cells" risk, and ring 0 is 4e-5 of the
compared volume, so the L1 does not see it. The exact density goes to 0
on the axis after the reflection (16 at r = 0.001, 58 at 0.05); the
axis cells hold ~40-56, the scheme's smeared version of that singular
profile. No `dt_initial`: the shocked gas bounds the first dt.

**Cost.** Up to the collapse the steps double per doubling (189, 378,
767 to t = 0.6 at order 1). After it dt is set by the axis prisms, hot
(c ~ 1-1.2) and compressed ~50x, whose width scales with dr dtheta: the
steps from 0.7 to 0.9 grow ~4x per doubling (3519 and 14061 in all at 50
and 100, order 1), the cost ~16x. Order 1: 100 s at 50, 22 min at 100 (CPU, 4 jobs on 4 cores); order 2:
7.3 min at 50, 118 min at 100. Extrapolated at 16x: 200 at order 1 ~6 h,
at order 2 ~31 h, against the ~15 min budget (Sedov 120 at order 2 was
90.6 min); hence the finest mesh at 100. To 0.6, 200 took ~8 min (order
1) and ~46 min (order 2) of CPU. The ctest therefore runs 50 to t = 0.6 only.
*Since v0.3.5* (Task 30, `NOTES.md`): 100 to t = 0.9 takes 5.8 min (order
1) and 23.5 min (order 2) of wall time at 2 threads, so 200 would take
~1.6 h and ~6.3 h, ~8 h overnight (likely ~20% less at 4 threads):
affordable, but skipped for now (Luca,
2026-12-20): the family stays as it is. The bit-identical speedups do not touch the
cause (dt from the axis prisms); changing that dt would be a physics
decision of its own.

![Guderley profiles at t = 0.6 and 0.9, and the shock trajectory](figures/profiles_guderley_100.png)

At 150 x 40, the finest mesh to t = 0.9 (`scripts/plot_guderley.py
--dumps DIR`, DIR from `convergence.py --keep-dumps`). Both orders sit on the exact profiles
except at the shocks and the start-up rings (r ~ 0.42 at 0.6, ~ 0.14 at
0.9); order 2 is closer behind the reflected shock (peak 75.5 against
70.7, exact 77.5) and in the axis pressure. No published 2D figure of
this problem was at hand to overlay.

## Sod on an uneven mesh (Task 35, paper Sec. 6.1)

The paper's Fig. 17: Sod with a 2x jump in resolution at x = 0.6, on our
first mesh with hanging nodes. `decks/sod_uneven.json` is `decks/sod.json`'s
100 x 2 x 2 forest with x >= 0.6 refined once (200 x 4 x 4 there). Reported,
not gated. The material from x = 0.6 is at x = 0.7326 at t = 0.2.

| Mesh | order 1 L1 | order 2 L1 | density at x = 0.733 (exact 0.26557) |
|---|---|---|---|
| uniform 100 x 2 x 2 | 1.909e-2 | 6.850e-3 | |
| uniform 200 x 4 x 4 | 1.236e-2 | 3.528e-3 | |
| fine for x >= 0.6 (the deck) | 1.893e-2 | 6.625e-3 | 0.27096 / 0.27150 (+2.0% / +2.2%) |
| fine for x < 0.6 | 1.326e-2 | 3.878e-3 | 0.25738 / 0.26113 (-3.1% / -1.7%) |

Coarse to fine gives the paper's up-shoot (Fig. 17, at x ~ 0.74), fine to
coarse a dip: Noh's type #2 error. The same jump with no hanging nodes
(`x_segments`) gives the same results to 3e-13 at order 1, so the hanging
nodes add nothing of their own there; at order 2 the jump's coarse cell
differs by 1.2%, through its x_c (`NOTES.md`, "Task 35"). The flow stays
1D to round-off. ctest: "hydro_run: Sod on an uneven forest".

![Sod on an uneven mesh, the shocked region](figures/profiles_sod_uneven.png)

`python3 scripts/plot_sod_uneven.py` (about 30 s).

## Sod in Euler mode (Task 36, paper Sec. 6.2, Fig. 19)

Indirect Euler: a Lagrangian step, then the swept-face remap back to the
initial mesh, every step (`decks/sod_euler.json`, `ale.mode = "euler"`).
Sod on the paper's 200 x 4 x 4 (cubic cells, [0, 1] x [0, 0.02]^2), order-2
hydro (SP-V) in every run, against the same mesh in Lagrange mode. Reported,
not gated; v0.4's gate compares Euler-AMR with this uniform Euler run
(`roadmap.md`, "v0.4 gate", item 2).

| Run | L1 density | steps | remaps | 1D: column spread, max \|v_y\|, \|v_z\| |
|---|---|---|---|---|
| Lagrange | 3.528e-3 | 427 | | 2e-13, 5e-15 |
| Euler, first-order remap | 9.694e-3 | 202 | 391 | 3e-14, 2e-15 |
| Euler, second-order remap | 3.702e-3 | 214 | 406 | 2e-14, 3e-15 |
| 100 x 2 x 2 (ctest): Lagrange | 6.85e-3 | 212 | | |
| 100 x 2 x 2: Euler, remap order 1 / 2 | 1.546e-2 / 7.25e-3 | 101 / 108 | 188 / 194 | round-off |

As the paper's Fig. 19: the first-order remap is much more diffusive (2.7x
the Lagrangian L1), and the second-order remap is close to the Lagrangian
run but above it (+5%), the difference at the contact, which the Euler
mesh smears over a few cells where the Lagrangian mesh keeps it in one.
The Euler runs take half the steps: their cells keep their size, the
Lagrangian ones behind the shock shrink. One remap moves a face at most
h/6 (the surrogate prisms, `decisions.md`, "Remap"), so most steps take two.
The flow stays 1D to round-off thanks to the ghost images at the walls in
the remap's gradients; without them the second-order run's columns
differed by 6.5e-3 (the paper's own "slight loss of 1D", which it blames
on its least-squares gradients at boundaries). Mass and total energy are
conserved to round-off (nothing crosses the ends, at rest by t = 0.2).
Task 42's FCR (`decisions.md`, "FCR") moved the second-order runs a
little: 3.710e-3 to 3.702e-3, the columns 2e-13 apart to 2e-14, and the
100 x 2 x 2 from 7.26e-3 to 7.25e-3.
ctest: "hydro_run: Sod in Euler mode against the Lagrangian run".

![Sod in Euler mode against Lagrange](figures/profiles_sod_euler.png)

`python3 scripts/plot_sod_euler.py` (about 45 s).

## Sod with static AMR regions (Task 37)

A check of the regridding machinery (`src/amr/`), not a gate problem:
Sod-AMR against the gate, by the criteria, is in the next section.
`decks/sod.json` (100 x 2 x 2) at order 2 with walls at both ends (so
mass and energy are conserved), regridded every 10 steps towards static
regions: [0.3, 0.8) to level 1 until t = 0.15, [0.45, 0.6) to level 2
from 0.02 to 0.1, after which everything coarsens back.

| Run | L1 density | steps | regrids | refined / coarsened | at first order |
|---|---|---|---|---|---|
| no AMR | 7.16e-3 | 212 | | | |
| static AMR | 5.39e-3 | 617 | 22 | 728 / 728 | 32 |

Mass and total energy conserved to 1e-15, the flow 1D (|v_y|, |v_z|
below 2e-16, each column's cells within 1e-12), the mesh back on 100 columns at
t = 0.2. The L1 drops because the shock and contact cross finer cells
for most of the run. ctest: "hydro_run: Sod with static AMR regions
conserves and stays 1D".

## Lagrange-AMR against the v0.4 gate (Task 38)

The gate's Lagrange-AMR items (`roadmap.md`, "v0.4 gate", items 1-4), by
`python3 scripts/amr_gate.py` on `decks/amr/`: Ao2 at T = 0.02, eps_T = 1/5,
a 1-cell buffer, regridding every 10 steps, lmax 2, order-2 hydro (SP-V)
and remap, the mesh first adapted to the initial state (`decisions.md`,
"AMR criteria"). Bounds fixed in Task 31; **items 1-4 pass; item 6 holds
on Sod-AMR, where it is gated** (since Task 40b; on Woodward-Colella and
Sedov reported, Luca 2026-12-27; the thin slab, below). The table is
Task 40b's re-run (the remap's fits without coarser cells, `decisions.md`,
"Remap"), its dumps bit-identical on the final build (Task 41, "v0.4
acceptance" below, with the figures). Task 42's FCR (`decisions.md`,
"FCR"), which the regrids' preprocessing remaps use too, leaves every
number of the table to its printed digits (the dumps differ by round-off,
the thin slab below). Run at one thread per job, 3-4 jobs at once, on a
loaded machine: the times are not measurements. Sedov's rows re-printed
in Task 46b (2026-12-30) against its corrected oracle (section "Sedov"):
before, against the first, the uniform 120 1.896e-2, Ao2 1.845e-2
(0.973x) and Adiff 1.896e-2 (1.000x). The re-run's dumps are
byte-identical to Task 42's, so every other number stands; the Sedov L1
of the re-runs listed below are against the first oracle. **Re-run in Task
49d** (2027-01-01) with SP-V's mirror images at symmetry walls, the values
in the table: Sod's digits hold; Woodward-Colella's uniform 125 was
7.848e-2, Ao2 8.598e-3 (0.110x), Adiff 5.370e-3 (its reference, the
uniform 500, is re-run with the images too); Sedov's uniform 120 was
1.930e-2, Ao2 1.907e-2 (0.988x), Adiff 1.930e-2. Against the old uniform
120 Ao2 would be 1.541x, over the bound: the comparator was re-measured
with the same limiter by Luca's decision (2027-01-01). The notes below the
table are from before Task 49d unless they say so.

| Problem | Run | L1 density | against | cells after a regrid, at most | steps | regrids |
|---|---|---|---|---|---|---|
| Sod (base 50 x 1 x 1) | uniform 200 x 4 x 4 | 3.528e-3 | | 3200 | 427 | |
| | **Ao2** | 3.651e-3 | **1.035x** (≤ 1.2) | **736** (≤ 1600) | 427 | 41 |
| | Ao2, no striding | 3.823e-3 | 1.083x | 750 | 427 | 389 |
| | Adiff, T = 0.05 | 3.502e-3 | 0.993x | 834 | 427 | 39 |
| Woodward-Colella (base 125 x 1 x 1) | uniform 125 x 1 x 1 | 8.658e-2 | | 125 | 1823 | |
| | **Ao2** | 9.176e-3 | **0.106x** (≤ 0.5) | **1462** (≤ 4000) | 7321 | 730 |
| | Adiff, T = 0.05 | 4.792e-3 | 0.055x | 1707 | 7324 | 594 |
| Sedov (base 30 x 30 x 1) | v0.3 uniform 120 | 3.050e-2 | | 14400 | 4946 | |
| | **Ao2** | 2.974e-2 | **0.975x** (≤ 1.2) | 24777 | 4946 | 465 |
| | Adiff, T = 0.05 | 3.050e-2 | 1.000x | 35067 | 4946 | 445 |

- *Conservation* (item 1): across every regrid of every run, mass,
  momentum and total energy change by at most 9.2e-15 relative, the mesh
  volume by 5.9e-15 (5.5e-15 before Task 42). No coarsening refused, no
  regrid held.
- *The entropy limiter* (Task 39b, `decisions.md`, "Second-order
  extension"): it fires on Woodward-Colella (32 cell-stages on the 500 x 4
  x 4 reference, 1 on the uniform 125, 96 on Ao2, 48 on Adiff) and on
  Sedov Ao2 (8), as in Task 39b's re-run.
- *Task 40b's re-run* against Task 39b's (the uniform runs unchanged, bit
  for bit by construction): Woodward-Colella Ao2's L1 drops 5.7% (9.120e-3
  to 8.598e-3, 0.116x to 0.110x), with 730 regrids instead of 595 (the
  criterion's fits changed with the remap's); Adiff 5.368e-3 to 5.370e-3.
  Sod Ao2 3.650e-3 to 3.651e-3 (1.035x held), at most 736 cells instead of
  757; no striding 3.821e-3 to 3.823e-3; Adiff held. Sedov Ao2 1.844e-2 to
  1.845e-2 (0.973x held), at most 24721 cells instead of 23853; Adiff
  held.
- *Woodward-Colella's reference* (500 x 4 x 4, uniform Lagrangian): its
  density spike at x = 0.7640, the paper's 0.764. L1 against it, excluding
  [0.7635, 0.7645], its columns' densities linear between centroids.
- *Sedov*: shock radius (densest cell) 0.9992 for both criteria (≤ 0.05
  from 1). Diagonal symmetry: mirror cells across x = y equal to 8.1e-13
  (v0.3's uniform: 1.5e-12); radial-bin spread 0.75 (v0.3: 0.73). The
  mesh grows with the blast: 1467 cells at t = 0.01, 8369 at 0.19, 14613 at
  0.42, 24721 at t = 1. Its refined cells are 4 deep in z (`decisions.md`,
  "Thin slab on the forest"), so 24721 cells cover less of the plane than
  the uniform 120's 14400. Same steps as the uniform 120: dt is set by the
  finest cells in both. Runtime at 4 threads: 26.0 min against the uniform
  120's 19.5, 1.33x (Task 41, one run, no other job running).
- *The stride* (paper: "the results are the same as without striding"):
  no striding gives 4.7% more L1 on Sod, with 9x the regrids. Each regrid
  refines and coarsens a few cells back and forth (2344 refinements
  against 409), and each preprocessing remap diffuses a little.
- *The paper's RMS metric* (Fig. 20, on the oracle's grid every 0.005, in
  % of the left density): 1.30% for Sod-AMR, 1.28% for the uniform run,
  against the paper's ~3.9% plateau. Our reading of its definition is
  uncertain (it does not give the normalization), so this is a parity
  pointer, not a comparison.
- *Without the initial adaptation*, Sod-AMR's L1 is 9.21e-3 (2.6x the
  uniform run's): the first 10 steps on the base mesh cover t = 0.04, and
  the Lagrangian cells keep that start.
- **Thin slab (item 6): holds on Sod-AMR, gated there since Task 40b; not
  on Woodward-Colella or Sedov, reported there since Luca's decisions of
  2026-12-27 (Tasks 40b, 40c), Woodward-Colella's beside the uniform 500
  x 4 x 4 reference's own.** Bounds: the largest |v_z| at most 1e-11 of
  the largest |V|, the z layers of every x-y column within 1e-11 in
  density (`backlog.md`, Task 40b). At the end of each run (|v_z| / max
  |V|, then the z layers' spread):

  | run | Task 39b | Task 40b | Task 42 |
  |---|---|---|---|
  | Sod-AMR, Ao2 | 9.4e-9, 4.5e-6 | **1.1e-14, 1.2e-13** | **7.4e-15, 6.0e-14** |
  | Sod-AMR, Adiff | 1.1e-4, 9.4e-10 | 6.0e-15, 2.0e-13 | 6.8e-15, 7.3e-14 |
  | Sod-AMR, no striding | | 8.9e-15, 1.9e-13 | 8.9e-15, 1.9e-13 |
  | Woodward-Colella-AMR, Ao2 | 3.0e-5 (absolute), up to 6e-6 | 3.1e-14, **1.7e-11** | 1.7e-14, 8.5e-12 |
  | Woodward-Colella-AMR, Adiff | | 1.6e-14, 1.4e-11 | 1.5e-14, **1.1e-11** |
  | Sedov-AMR, Ao2 | 1.5e-5 (absolute), up to 6e-6 | **3.9e-5, 1.8e-6** | **3.9e-5, 1.8e-6** |
  | Sedov-AMR, Adiff | | 2.9e-8, 1.8e-6 | 2.9e-8, 1.8e-6 |

  The layers parted in the regrid's AMR remap: on a cell next to a coarser
  one the remap's least squares read the profile's curvature as a gradient
  across the slab, and a refined cell's children took it; the next hydro
  step turned it into transverse velocity. Fixed in Task 40b (the fit
  leaves the coarser cells out, `decisions.md`, "Remap"). What remains is
  not AMR's (`NOTES.md`, "Task 40b"). On Sedov, near the axis, a cell that
  is the fastest of its stencil but for round-off among its own z layers
  gets an SP-V velocity factor of that round-off over a small projected
  jump, and the factor scales its whole velocity gradient: the round-off
  comes back larger, in bursts as the shock enters each new ring of cells.
  A uniform 60 x 60 x 4 slab without AMR does the same (first order and
  unlimited second order stay at 1e-14). Task 40c's split of the factor
  keeps that slab at round-off but makes gated numbers worse, so SP-V
  stays and item 6 on Sedov is reported, not gated (section "SP-V's
  split" below). On Woodward-Colella the z
  layers' spread grows steadily at the density spike: the uniform 500 x 4
  x 4 reference ends at 1.0e-11 by itself (7325 steps). Task 42's FCR, in
  the preprocessing remaps, brings Ao2 within the bound (8.5e-12) and
  Adiff to 1.1e-11, just over it: the scheme's own round-off at the spike
  is as large, so item 6 there stays reported.

## Euler-AMR against the v0.4 gate (Task 39)

The gate's Euler-AMR items (`roadmap.md`, "v0.4 gate", items 1-4), by
`python3 scripts/amr_gate.py --modes euler`: the decks of the Lagrange-AMR
section above with `ale.mode` `"euler"` (remap order 2 every step; the
regrid follows the step's remap and the regridded mesh becomes the one
remapped back to, `decisions.md`, "AMR"). Bounds fixed in Task 31; **items
1-3 pass; item 6 holds on Sod and Woodward-Colella Euler-AMR, where it is
gated** (Sod's since Task 40b, Woodward-Colella's since Task 42; on Sedov
reported, Luca 2026-12-27; the thin slab, below). The table is Task 42's
re-run, with its FCR (`decisions.md`, "FCR"), against Task 40b's below
(whose dumps the final build of v0.4 gave bit for bit, Task 41, "v0.4
acceptance" below). Run at one thread per job, 3-4 jobs at once, on a
loaded machine: the times are not measurements. Sedov's rows re-printed
in Task 46b (2026-12-30) against its corrected oracle: before, against
the first, 1.896e-2 and Euler-AMR 1.087e-1 (5.73x); the Sedov L1 of the
re-runs listed below are against the first oracle. **Re-run in Task 49d**
(2027-01-01) with SP-V's mirror images, the values in the table: Sod's
digits hold; Woodward-Colella's uniform 125 was 2.440e-1, Ao2 9.711e-2
(0.398x), Adiff 9.010e-2; Sedov Euler-AMR 1.100e-1. The notes below the
table are from before it.

| Problem | Run | L1 density | against | cells after a regrid, at most | steps | regrids |
|---|---|---|---|---|---|---|
| Sod (base 50 x 1 x 1) | uniform 200 x 4 x 4, Lagrange | 3.528e-3 | | 3200 | 427 | |
| | uniform 200 x 4 x 4, Euler | 3.702e-3 | 1.049x Lagrange (Fig. 19) | 3200 | 214 | |
| | **Euler-AMR, Ao2** | 4.038e-3 | **1.091x** uniform Euler (≤ 1.2) | **925** (≤ 1600) | 211 | 21 |
| | Euler-AMR, Ao2, no striding | 3.853e-3 | 1.041x | 876 | 214 | 142 |
| | Euler-AMR, Adiff, T = 0.05 | 3.632e-3 | 0.981x | 1093 | 210 | 20 |
| Woodward-Colella (base 125 x 1 x 1) | uniform 125 x 1 x 1, Euler | 2.457e-1 | | 125 | 575 | |
| | **Euler-AMR, Ao2** | 9.307e-2 | **0.379x** (< 1) | 1630 | 2280 | 224 |
| | Euler-AMR, Adiff, T = 0.05 | 9.016e-2 | 0.367x | 2393 | 2284 | 223 |
| Sedov (base 30 x 30 x 1), reported | v0.3 uniform 120, Lagrange | 3.050e-2 | | 14400 | 4946 | |
| | Euler-AMR, Ao2 | 1.101e-1 | 3.61x | 32792 | 4768 | 442 |

- *Conservation* (item 1): across every regrid of every Euler-AMR run, mass,
  momentum and total energy change by at most 8.3e-15 relative, the mesh
  volume by 7.0e-15. No coarsening refused, no regrid held: the Euler mesh
  is regular, so the guard never acts. The preprocessing moves nodes only
  by an ulp (Alg. 2's corner means against the forest's lattice formula;
  2 preprocessing remaps on Sod-AMR, 5 on Sedov).
- *Woodward-Colella* needed the numerical failure policy in Task 39
  (`decisions.md`): at the blast waves' collision one second-order step in
  each run (uniform 125 at t = 0.0258, Euler-AMR at 0.0274) was redone at
  first order. Without it all three runs stopped there, and so did the
  uniform 500 x 4 x 4 in Euler mode. The cause was traced (`NOTES.md`,
  "After Task 39"), and since Task 39b the entropy limiter (`decisions.md`,
  "Second-order extension") gets every run through with no step redone:
  it fires in 11 cell-stages on the uniform 125, and 192 on each Euler-AMR
  run (Task 40b: 12, 208 on Ao2 and 176 on Adiff; 192 each before it). In
  Task 39, with the retry, the L1s were 2.516e-1 (uniform 125), 9.939e-2
  (Ao2, 0.395x) and 9.215e-2 (Adiff); in Task 39b's re-run 9.958e-2
  (0.396x) and 9.219e-2. Euler-AMR's L1 is 11.3x Lagrange-AMR's
  (8.598e-3), the paper's "much higher". Euler-AMR takes 2280 steps
  against Lagrange-AMR's 7319: the Euler cells do not shrink in the
  shocked shells.
- *Task 40b's re-run* against Task 39b's (the uniform runs unchanged, bit
  for bit by construction): Sod Euler-AMR's L1 drops 1% (4.086e-3 to
  4.047e-3, 1.101x to 1.091x), with at most 925 cells instead of 855; no
  striding 3.890e-3 to 3.870e-3, Adiff 3.630e-3 to 3.635e-3.
  Woodward-Colella 9.958e-2 to 9.938e-2 (0.396x to 0.395x), Adiff 9.219e-2
  to 9.217e-2; Sedov's L1 held.
- *Task 42's re-run* against Task 40b's (its FCR changes the uniform Euler
  runs too): Sod Euler-AMR 4.047e-3 to 4.038e-3 (1.091x held, the uniform
  Euler run 3.710e-3 to 3.702e-3), no striding 3.870e-3 to 3.853e-3,
  Adiff 3.635e-3 to 3.632e-3. Woodward-Colella Euler-AMR 9.938e-2 to
  9.711e-2, 0.395x to 0.398x: the uniform 125 Euler run drops more,
  2.517e-1 to 2.440e-1; Adiff 9.217e-2 to 9.010e-2. Sedov Euler-AMR
  (reported) 1.086e-1 to 1.087e-1. The FCR limits fewer faces
  (Woodward-Colella Euler-AMR 8205 against 50388, Sod Euler-AMR 2193
  against 3964), and its safety net zeroes no cell in any run.
- *Sedov Euler-AMR* (reported, not gated): shock radius (densest cell)
  0.9906, L1 5.7x the uniform Lagrangian 120's. The Euler mesh smears the
  thin shell, as the paper's lmax = 2 Euler-AMR does (Fig. 29). Diagonal
  symmetry to 2.4e-12 (3.5e-6 before Task 42's FCR), radial-bin spread
  0.53 (Lagrange-AMR: 0.75). The mesh grows with the blast: 1523 cells at
  t = 0.01, 9188 at 0.21, 22047 at 0.58, 32820 at t = 1.
- *The stride*: no striding gives Sod 4% *less* L1 than every 10 steps,
  where Lagrange-AMR had 4.7% more. Not traced. A likely reason: Task 38
  put Lagrange's loss down to each regrid's preprocessing remap, and on the
  Euler mesh there is none to speak of (its nodes sit on their lattice
  points), so more frequent regrids just follow the fronts more closely.
- *The paper's RMS metric* (Fig. 20): 1.09% for Sod Euler-AMR, 1.05% for
  the uniform Euler run, against the paper's ~4.9% Euler-AMR plateau (the
  same uncertain normalization as in the Lagrange section).
- **Thin slab (item 6): holds on Sod Euler-AMR, gated there since Task
  40b, and on Woodward-Colella Euler-AMR since Task 42's FCR, gated again;
  not on Sedov, reported there since Luca's decisions of 2026-12-27
  (Tasks 40b, 40c).** As in the Lagrange section (|v_z| / max |V|, then
  the z layers' spread, at the end):

  | run | Task 39b | Task 40b | Task 42 |
  |---|---|---|---|
  | Sod Euler-AMR, Ao2 | 5.0e-8, 3.3e-5 | **4.1e-14, 7.7e-13** | **4.6e-15, 7.1e-14** |
  | Sod Euler-AMR, Adiff | | 3.7e-15, 9.9e-14 | 4.1e-15, 3.3e-14 |
  | Sod Euler-AMR, no striding | | 2.7e-15, 4.2e-13 | 3.8e-15, 4.4e-14 |
  | Woodward-Colella Euler-AMR, Ao2 | 2.5e-4 (spread) | **3.5e-8, 8.2e-6** | **4.2e-14, 2.4e-12** |
  | Woodward-Colella Euler-AMR, Adiff | | 4.9e-9, 3.8e-7 | 5.1e-14, 2.3e-12 |
  | Sedov Euler-AMR | 3.0e-4 (spread) | **1.2e-7, 3.2e-5** | **2.7e-9**, 1.8e-12 |

  The regrid's AMR remap parted the layers on Sod (1.3e-4 in density at
  one regrid of ctest's half-size run, 1.7e-3 at another), as in Lagrange
  mode; fixed in Task 40b. On Woodward-Colella the remap's FCR amplifies
  round-off tenfold per step next to the left wall (from step 197, as the
  rarefaction arrives), and a uniform 250 x 2 x 2 Euler run without AMR
  loses its 1D the same way (3.6e-5 at the peak): its coefficient, bounded
  by the corrected internal energy, moves by its margin over a weak slope
  and multiplies the momentum correction (`NOTES.md`, "Task 40b"). Task
  42 fixed it (`decisions.md`, "FCR"; `NOTES.md`, "Task 42"): the
  coefficient on the mass and momentum no longer reads the internal
  energy's upper bound, and the uniform 250 x 2 x 2 stays within 4.1e-12
  at every step. On Sedov Euler-AMR the fix brings the z layers to
  1.8e-12 in density, but |v_z| still ends at 2.7e-9 of max |V|: SP-V's
  mechanism of the Lagrange section, which Task 40b found there too. The paper reports a loss of 1D in its Euler-AMR Sod too
  (Fig. 22), which it puts down to its least squares near boundaries.

## v0.4 acceptance (Task 41)

The v0.4 gate (`roadmap.md`, "v0.4 gate") on the final build: the source
of Task 40c, as Task 41 changed scripts and docs only. Numbers and costs
in `NOTES.md`, "Task 41".

- *Items 1-4 and 6* (`amr_gate.py`, both modes): **pass**. Its 18 dumps
  are bit-identical to Task 40b's kept gate dumps (SHA-256), so the
  tables of the two sections above stood (Task 42 has moved them since).
  No step is redone at first order. Item 6 holds on Sod-AMR in both
  modes, where it is gated; on Woodward-Colella and Sedov it is reported
  (Luca, 2026-12-27; Woodward-Colella Euler-AMR's gated again since Task
  42).
- *Item 5, the switch to the forest*: **pass**. ctest's "producers"
  tests (the ctest decks across the switch, Task 34) pass. The tables of
  `make_report.py --expensive --fresh` are this catalog's, every number,
  and its 86 convergence dumps are bit-identical to Task 39c's. The
  hand-rolled mesh still gives Task 26's hashes (`benchmark.py`, all 8
  decks).
- *Item 7, threads and ranks*: **pass**. Every dump bit-identical at 1, 2
  and 4 threads, from the build without OpenMP and on 1, 2 and 4 MPI ranks:
  the benchmark's 7 forest decks (`benchmark.py`, against their reference
  hashes), and the AMR gate's runs against the gate's own dumps, with the
  same AMR summary, entropy-limiter and redo lines in their logs. The
  gate's Sod and Woodward-Colella runs but the reference (14) ran in full
  in every configuration. Sedov-AMR, both modes, ran to t = 0.1 (752 and
  714 steps, 61 and 59 regrids; Luca, 2026-12-28: identity checks run
  short), against one-thread runs of the same cut decks, and Sedov-AMR in
  Lagrange mode in full at 4 threads. Not checked across configurations:
  Sedov-AMR after t = 0.1 other than that run (its 8 entropy-limited
  cell-stages come after 0.1), Sedov-AMR Adiff, and the 500 x 4 x 4
  reference (a uniform forest deck, as the benchmark's).

`make_report.py --expensive` now runs the AMR gate as well, and writes its
tables, its checks and three figures after the paper's (parity pointers,
not comparisons):

![Sod-AMR in both modes: density and refinement level](figures/profiles_sod_amr.png)

*Sod-AMR at t = 0.2* (paper Figs. 21-22): density against x over the
whole tube, then close-ups of the rarefaction's tail, the contact and the
shock, with each column's level beneath; Lagrange-AMR above, Euler-AMR
below, Ao2 and Adiff against the uniform 200 x 4 x 4 run of the same mode.
The Euler runs spread the contact over 6 cells of the finest level
(between 5% and 95% of its jump), the Lagrangian ones over 1, as in the
paper's Fig. 22. Ao2 (a second difference) leaves stretches of the
rarefaction fan at level 1, where the profile is nearly linear; Adiff
keeps them at level 2.

![Woodward-Colella-AMR in both modes: density and refinement level](figures/profiles_woodward_colella_amr.png)

*Woodward-Colella at t = 0.038* (paper Figs. 25-26): against the uniform
500 x 4 x 4 Lagrangian reference, with the window around its spike that
L1 excludes shaded. Lagrange-AMR follows the reference through both
shocked shells. Euler-AMR smears them (its L1 11.3x Lagrange-AMR's, the
paper's "much higher"), yet stays well ahead of the uniform 125 Euler run.

![Sedov-AMR in both modes: final meshes, density against radius, cells over time](figures/sedov_amr.png)

*Sedov-AMR at t = 1* (paper Figs. 28-29): the final meshes coloured by
density, Lagrange-AMR as the Voronoi cells of its centroids (the dumps
carry no connectivity, so its moved cells are approximated) and Euler-AMR
as its exact lattice squares; density against radius; the cell count over
time against the uniform 120 x 120 x 1's 14400. Lagrange-AMR's peak
density matches the uniform 120's (6.179 for both), Euler-AMR's stays at
4.65: at lmax = 2 the Euler mesh smears the shell, as in the paper's
Fig. 29.

## SP-V's split, measured and not adopted (Tasks 40c and 43)

`"scheme": {"limiter": "sp-v-split"}` (`decisions.md`, "Limiter: SP-V
split"; never the default, removed in Task 43) gave the part of the
velocity gradient across u = V_c / |V_c| factors of its own, so that a
speed maximum's round-off is not amplified (Task 40b): one per cell
bounding its length (a disk, Task 40c), then one per corner along its own
direction (Task 43). Both keep the uniform 60 x 60 x 4 Sedov slab at
round-off (in density across the z layers and |v_z| of max |V|, at worst
over 120 steps: 1.0e-14 and 8.5e-16, then 1.0e-14 and 9.5e-16, against
SP-V's 2.5e-6 and 2.3e-7), and ctest's 10 x 10 x 2 slab too. But both
move gated numbers for the worse, beyond Task 40c's stop condition and
Task 43's go/no-go (no gated L1 more than 5% above SP-V's): **Eq. 7
stays**, and item 6 on Sedov is reported, not gated (Task 40b, decision
1(b)). Order 2 with the split in place of SP-V, from `convergence.py` and
`amr_gate.py` (every other number equal to its printed digits, Sod, Noh,
LeBlanc, Sod-AMR and Woodward-Colella-AMR included; bold where worse):

| run | SP-V | split (Task 40c) | split (Task 43) |
|---|---|---|---|
| Saltzman 50 / 100 / 200 | 7.041e-2, 3.104e-2, 1.557e-2 | **7.435e-2, 3.294e-2, 1.659e-2** | 5.506e-2, 2.777e-2, 1.376e-2 |
| Sedov 30 / 60 / 120 | 1.043e-1, 4.842e-2, 1.896e-2 | 6.190e-2, 3.762e-2, **2.361e-2** | 5.564e-2, 3.979e-2, **2.630e-2** |
| Kidder 10 / 20 / 40 | 2.836e-3, 8.276e-4, 2.315e-4 | **2.837e-3, 8.277e-4**, 2.315e-4 | 2.836e-3, **8.277e-4**, 2.315e-4 |
| Guderley at 0.6, 50 / 100 / 200 | 8.511e-2, 4.968e-2, 2.573e-2 | **8.817e-2, 5.025e-2, 2.586e-2** | **8.817e-2, 5.025e-2, 2.586e-2** |
| Guderley at 0.9, 50 / 100 | 1.209e-1, 6.155e-2 | 1.203e-1, **6.169e-2** | 1.203e-1, **6.169e-2** |
| Sedov-AMR, Ao2 | 1.845e-2 (0.973x) | **2.2675e-2 (1.196x**, bound 1.2x) | **2.5096e-2 (1.324x, over the bound)** |
| Woodward-Colella Euler-AMR, Adiff | 9.217e-2 | 9.216e-2 | 9.0105e-2, SP-V's since Task 42 |

(Sedov's L1 in this table are against the first Sedov oracle, as
measured; Task 46b corrected it, section "Sedov". Re-measured from the
same dumps against the corrected one: SP-V 1.101e-1, 5.027e-2, 1.930e-2
and Sedov-AMR 1.907e-2 (0.988x); Task 40c's split 6.353e-2, 3.940e-2,
2.261e-2 (17% above SP-V at 120, from 25%) and Sedov-AMR 2.178e-2
(1.128x); Task 43's 5.846e-2, 4.003e-2, 2.500e-2 (29.5% above, from 39%)
and Sedov-AMR 2.362e-2 (1.224x, still over the bound). The split's cells
just inside r = 1 are denser than SP-V's (mean 5.5-5.7 against 4.9 at
120), so its L1 fell with the oracle where SP-V's rose; both verdicts
stand.)

Task 40c's split bounds the part across u by its length only (a disk about
zero): a corner can get a part across u that no control has, in any
direction across u. Where u is not the flow's direction, at the foot of a
shock running into gas at rest (near-rest cells, or cells just set
moving), the room is a large share of the jump and the split passes that
part nearly unlimited, where SP-V's chi_V cut it. The entropy limiter
fires far more (Saltzman 50: 632 cell-stages, none with SP-V; Guderley 100:
58383, 94 with SP-V), and the gas ahead of Sedov's shock moves
(`NOTES.md`, "Task 40c"). Item 6 with the split: Woodward-Colella-AMR
within the bound (2.0e-14, 5.7e-12; SP-V's 1.7e-11 is not); Sedov-AMR
4.3e-5, 1.5e-10 (SP-V 3.9e-5, 1.8e-6), from an odd-even mode in z of its
own at near-rest cells ahead of the shock; Sedov Euler-AMR 1.5e-8, 9.1e-6;
Woodward-Colella Euler-AMR 1.2e-9, 1.8e-7.

Task 43's split bounds it along each corner's own direction e (within the
controls' largest (V' - V_c) . e, the mirror images across Symmetry faces
among the controls, Eq. 7 at near-rest cells; `decisions.md`). That keeps
Barth-Jespersen's property across u, and the entropy limiter fires about
as often as with SP-V (Saltzman 50: none; Saltzman 100: 159 cell-stages,
SP-V 186; Guderley 100: 130, SP-V 94). Saltzman is 10-22% and Sedov 30
and 60 47% and 18% below SP-V, and Guderley matches Task 40c's numbers to
four digits. But Sedov 120 is 39% above SP-V (its rate from 60 0.60, SP-V
1.35), and Sedov-AMR 36% (1.324x of uniform 120's, over its bound's
1.2x): the error is at and behind the shock at every angle, mass ahead of
r = 1 and a deficit behind it,
not at the symmetry walls (`NOTES.md`, "Task 43"). The go/no-go is not
met, so the split was removed. Every other v0.4 number is SP-V's to its
printed digits (Sod-AMR, Woodward-Colella-AMR, both Euler-AMR runs and
their uniform comparators). Item 6 with it: Sedov-AMR 4.1e-5, 1.8e-11
(SP-V 3.9e-5, 1.8e-6: the layers held, |v_z| did not); Sedov Euler-AMR
3.5e-9, 1.8e-12 (L1 1.1257e-1, SP-V 1.0872e-1, reported); Woodward-Colella
Euler-AMR 4.5e-14, 2.1e-12, within the bound as SP-V's; Woodward-Colella-AMR
in Lagrange mode 2.1e-14, 1.2e-11 (SP-V 8.5e-12, reported).

## Cylindrical problems in 3D (Task 45, v0.5 gate item 1)

`python3 scripts/cylindrical_3d.py` runs Kidder at 10, 20 and 40 (the
forest) and Guderley at 50 and 100 to t = 0.9 (the structured mesh, for
its axis), both orders (order 2 with SP-V), each on its v0.3 slab and on
4 z layers, `decks/convergence/<problem>_z4_<n>.json` (the slab's deck
with 4 cells in z, each as thick as the slab: the radial cell size),
measured by `convergence.py` as the slabs are. A cylindrical flow is
z-invariant, so in exact arithmetic the 4-layer run is the slab run. One
build (Task 44's source), each run at one thread but Guderley 100 at
order 2 on 4 layers at two; costs and the trace in `NOTES.md`, "Task 45".

**Kidder (gated): met.** Every gated number of each 4-layer run (the L1
and its rate, the inner and outer radii, order 2's entropy) equals the
slab run's at the digits the Kidder section prints, and the slab runs
give those digits, so v0.3's Kidder bounds hold in 3D; `convergence.py`'s
v0.3 Kidder gate passes on the 4-layer runs too. Each number below is the
slab's and the 4 layers' alike; the difference is the largest over the
L1, rate, radii and entropy, relative and unrounded; item 6's two
quantities (reported) at the final dump, t = tau_1:

| n, order | L1 (rate) | radii | entropy | steps | 4 layers - slab | \|v_z\| / max \|V\| | z-layer density spread |
|---|---|---|---|---|---|---|---|
| 10, 1 | 6.780e-03 | 0.43938, 0.49651 | 0.360 | 221 | 1.2e-13 | 1.1e-15 | 4.0e-14 |
| 20, 1 | 3.842e-03 (0.82) | 0.44478, 0.49834 | 0.180 | 450 | 1.3e-13 | 3.2e-15 | 1.0e-13 |
| 40, 1 | 2.090e-03 (0.88) | 0.44741, 0.49919 | 0.090 | 910 | 2.7e-12 | 6.9e-15 | 2.8e-13 |
| 10, 2 | 2.836e-03 | 0.44907, 0.49913 | 0.0195 | 227 | 7.9e-13 | 3.8e-14 | 8.8e-14 |
| 20, 2 | 8.276e-04 (1.78) | 0.44977, 0.49978 | 0.0100 | 456 | 1.2e-11 | 4.2e-13 | 3.5e-13 |
| 40, 2 | 2.315e-04 (1.84) | 0.44994, 0.49995 | 0.0050 | 915 | 3.6e-11 | 9.6e-12 | 6.1e-12 |

Item 6 is within v0.4's 1e-11 on every Kidder run, closest at 40, order
2. ctest's "Kidder 10 on 4 z layers is its slab" checks the 10 runs cell
by cell at both orders (density within 1.4e-13 of the slab's).

**Guderley (reported).** Order 1 at 50 and 100 and order 2 at 50: every
number equal to the slab's at its printed digits (the L1 at 0.6 and 0.9,
their rates, the shock at 0.6, the steps; the trajectory, peak density
and ring spread too), within 6.4e-11 unrounded (the ring spread at order
2, 50: 4.9e-9 of 3.15). Order 2 at 100 is not:

| Guderley 100, order 2 | slab (printed) | 4 layers | relative difference |
|---|---|---|---|
| L1 at 0.6 (rate) | 4.968e-02 (0.78) | 4.968e-02 (0.78) | 4.7e-5 |
| L1 at 0.9 (rate) | 6.155e-02 (0.97) | **6.160e-02** (0.97) | 8.0e-4 |
| shock at 0.6 | 0.2584 | 0.2584 | 6.6e-6 |
| peak density at 0.9 | 75.48 | **75.50** | 2.6e-4 |
| ring spread at 0.9 | 2.33 | **2.68** | 0.15 |
| steps | 15044 | **15431** | 2.6e-2 |

Item 6, worst over the 8 dumps (t = 0.1, ..., 0.7 and 0.9): order 1
2.4e-15 and 1.8e-14 at 50, 6.7e-15 and 6.2e-14 at 100, within 1e-11;
order 2 7.7e-12 and 5.2e-10 at 50, 3.7e-5 and 1.8e-3 at 100 (t = 0.5),
above it. Order 2 below order 1 at 0.9 still holds on 4 layers (6.160e-2
against 1.041e-1).

**Why Guderley 100 at order 2 departs: SP-V's factor at a speed maximum,
no defect in z.** Its layers stay at round-off to t = 0.17, then part in
jumps: in a column behind the converging shock, from 1.5e-13 to 2e-12 at
step 145 and from 3e-12 to 6.6e-10 at step 161, with no entropy-limited
cell before t = 0.2; layers 0 and 3 (at the z walls) go one way, 1 and 2
the other. A diagnostic build printing Eq. 7's factors there: at step
161 the column's cells are the fastest of their stencil in x-y, so the
slab's chi_V is exactly 0 (Barth-Jespersen's max a_i - d is 0, the cell's
own value among the controls); on 4 layers its z neighbours, as fast as
it but for round-off, can be faster, and chi_V = eps / max_j (b_j - d)
becomes 2e-8 to 6.7e-6, different in each layer (chi_P 1e-8 to 1e-7,
the slab's ~1e-11). That factor scales the whole velocity gradient, the
hoop strain included: SP-V's amplification of round-off across layers,
known since Task 40b, that Task 43 could not remove without losing
accuracy (Eq. 7 stays). Controls, the slab with its round-off moved:
shifted in z (to [0.06, 0.08] at 100, [0.12, 0.16] at 50) it gives every
printed number and the same steps, its density within 1.6e-13 of the
slab's to t = 0.7 and 5.5e-10 at 0.9; on its sector rotated by 30
degrees, to t = 0.2, within 2.8e-13. And planar Noh at order 2 behaves
alike on 4 layers in y and in z (`NOTES.md`): the order-2 path treats z
as it treats y.

## Sedov on the cube (Task 46, v0.5 gate item 6)

`python3 scripts/spherical_3d.py` runs Georges' thesis's Sedov (Sec.
3.5) on `decks/spherical/sedov_cube_<n>.json`: the cube [0, 1.2]^3 in
n^3 cells on the brick forest, gamma = 1.4, rho = 1, P = 1e-6 at rest,
E = 0.106384 in the origin cell (`initial.energy_spike`'s point form),
walls on all six sides, t = 1; 20^3 and 40^3 at both orders (order 2
with SP-V), 40^3 in Euler mode (order 2, remap order 2), 80^3 at order
2. Exact: ExactPack `Sedov(geometry=3, eblast = 8 x 0.106384 =
0.851072)` in `tests/oracle_data/sedov_sphere.json` (r in [0, 2.1] at
ExactPack's own 3001 evaluation points, shock at r = 1.00000003, rho 6
behind it). Metrics (`decisions.md`, "v0.5 setups") at the centroid's
radius r = |x_c|: L1 = sum_c |rho_c - rho(r_c)| V_c over the cube (not
per unit length, so not comparable with the 2D tables); shock = the
densest cell's radius; spread = the largest max - min of density over a
radial bin one cell wide, behind the shock (v0.3's); permutation error =
the largest (max - min) / min of density over a cell and its images
under the six permutations of (x, y, z), the cells matched by their
centroids at t = 0. Reported, not gated. One build (Task 45's source
with this task's point spike), each run at one thread but 80^3 at two;
costs in `NOTES.md`, "Task 46".

| n, order | L1 (rate) | shock | peak rho | spread | permutation error | steps |
|---|---|---|---|---|---|---|
| 20, 1 | 1.383e-01 | 0.989 | 4.13 | 1.86 | 2.3e-14 | 332 |
| 40, 1 | 1.016e-01 (0.44) | 0.991 | 4.85 | 2.46 | 4.7e-14 | 712 |
| 20, 2 | **1.495e-01** | 0.995 | 4.94 | 1.50 | 1.8e-14 | 336 |
| 40, 2 | 1.013e-01 (0.56) | 0.999 | 5.61 | 2.14 | 4.6e-14 | 727 |
| 20, 2, before Task 49d | 1.259e-01 | 0.993 | 4.95 | 1.53 | 2.1e-14 | 340 |
| 40, 2, before Task 49d | 9.327e-02 (0.43) | 0.998 | 5.61 | 2.14 | 4.6e-14 | 749 |
| 80, 2, before Task 49d | 5.579e-02 (0.74) | 1.000 | 5.97 | 1.13 | 1.2e-13 | 1802 |
| 40, 2, Euler, before Task 49d | 2.165e-01 | 0.996 | 3.13 | 0.92 | 2.5e-13 | 1934 |

**Since Task 49d** (2027-01-01, SP-V's mirror images at the walls) order
2's L1 is 19% and 9% higher at 20 and 40: **above order 1's at 20** (1.495e-1
against 1.383e-1) and level with it at 40 (1.013e-1 against 1.016e-1).
80^3 (~6 h) and Euler (~2 h) were not re-run, so their rows, the text, the
tables and the figure below are from before it. The node crossing and the
non-convex cells stay (7 cells with a non-positive corner volume at 40, was
10). Order 2's higher L1 is its front's place, 0.8% too far out at 20 (order
1's 0.3%), a captured shock's O(h) offset (Task 49e): against the exact
profile moved by that much its L1 is 0.088 at 20 and 0.052 at 40, order 1's
0.136 and 0.100 (`NOTES.md`, "Task 49f").

Every run reaches t = 1 with no step redone at first order and no
entropy-limited cell-stage. The shock is within 0.011 of 1 in every run,
order 2 below order 1 at 20 and 40, and the peak density rises toward
the exact 6 with resolution and order. At 80^3, order 2, the shock is at
0.9998 and the peak 5.97, the L1 rate 0.74 from 40 against 0.43 from 20
to 40: the shock is only 17 and 33 cells from the origin at 20 and 40,
short of the asymptotic range, and the rate rises toward the first order
a shock allows. Against the
thesis at 20^3 (its Figs. 3.13a and 3.14a, read off): peak ~4.3 at order
1 (ours 4.13) and ~4.5 with its SP limiter (ours 4.95 with SP-V), the
shock at r = 1 in both. The spread mixes in the steep profile across a
bin next to the shock (as in 2D), so it grows with the peak.

**Symmetry.** The permutation error is at round-off in every run: the
six images of a cell agree to 2e-14 to 1.2e-13 in the Lagrangian runs,
growing with the steps (6e-17 to 7e-17 a step in each).
Euler's at 40^3, 2.5e-13, is 5.4x the Lagrangian run's at order 2:
within the gate's 10x, so no task (Task 42's robust FCR coefficients
hold on a 3D flow). The axis rows against the diagonal (each row's
densest cell, its density and radius; the three axes alike):

| n, order | axis rows | diagonal |
|---|---|---|
| 20, 1 | 4.00 at 0.999 | 3.88 at 0.980 |
| 40, 1 | 4.66 at 1.004 | 4.70 at 0.981 |
| 20, 2 | 4.75 at 0.996 | 4.23 at 0.986 |
| 40, 2 | 5.25 at 1.005 | 5.32 at 0.996 |
| 80, 2 | 5.67 at 1.000 | 5.84 at 0.999 |
| 40, 2, Euler | 2.96 at 1.005 | 2.87 at 1.013 |

In the Lagrangian runs the diagonal's densest cell is 0.008-0.024 behind
the axes' at 20 and 40 and 0.001 at 80 (its cells are sqrt 3 times
further apart in r, so it samples the profile more coarsely); its peak is
below the axes' at 20 and above them at 40 and 80.

**The thesis's node crossing and non-convex cells: reproduced, around
the origin cell.** The thesis shows, at both orders with its SP limiter,
node crossing along the axes and non-convex cells at 45 degrees on a
symmetry plane (Figs. 3.13b, 3.14b), flaws its 2D EUCCLHYD does not
have. Each node's place in the brick's lattice, from a one-step run of
the same deck (the dumps carry no connectivity, but the forest's node
order depends only on the mesh), shows the same in our runs, in the same
few cells at every resolution:
- *Node crossing on the axes:* node 1 of each axis (the origin cell's far
  corner on it) ends beyond node 2: at 20^3 0.6072 against 0.6069 (order
  1) and 0.6430 against 0.6302 (order 2), at 40^3 0.5057 against 0.5027
  and 0.5429 against 0.5306, at 80^3 0.4528 against 0.4412 (order 2).
  So the face of each symmetry plane between them and the next row is
  crossed (a bowtie: two corners turning the wrong way), 2 per plane,
  mirror images about its diagonal, 15-16.5 degrees from the axis at r
  0.42-0.61.
- *Non-convex cells at 45 degrees:* on each plane, the faces at the
  origin cell's corner on the plane's diagonal and the next out have a
  reflex corner (3 per plane at order 1, 2 at order 2); in 3D, 16 cells
  at order 1 and 10 at order 2 have a non-positive corner volume (the
  triple product of the edges at a corner), 15-55 degrees from the
  nearest axis, r 0.44-0.79.
- The counts are the same at 20, 40 and 80 (order 2): the flaws stay in
  the cells around the expanded origin cell (r ~0.4-0.8 at t = 1, nearer
  the origin as the mesh is refined), they do not spread outward along
  the axes, and no cell's volume goes negative (every run finishes, no
  step redone).

![Sedov on the cube: radial density and the mesh on z = 0](figures/sedov_cube.png)

**Euler mode** (40^3): the mesh is the initial one, so it has none of
these. Its L1 is 2.3x the Lagrangian run's (the remap's diffusion: peak
3.13 against 5.61), the shock at 0.996; the FCR limited 81 faces over
1934 remaps, no cell's mass and momentum corrections limited by the
energy bound and none zeroed. 1934 steps against 749: its cells stay
small where the gas is hottest (dt 5.7e-4 at t = 1, against 1.7e-3 in
Lagrange mode, where the central cells have expanded).


- **Grid Convergence Index / Richardson extrapolation** (Roache) — run every
  test at ≥3 resolutions, assert observed order matches formal order, not
  just "passes at one resolution."
- **Method of Manufactured Solutions** — the only rigorous way to verify the
  AMR remap/refine/coarsen operator in isolation (relevant from v0.4 on);
  none of the exact-solution tests above isolate AMR from the base hydro
  scheme.

## Kidder on the eighth shell (Task 49, v0.5 gate item 2)

`python3 scripts/kidder_shell.py` runs Georges' thesis's spherical Kidder
(Sec. 3.6) on `decks/spherical/kidder_shell_<n>.json`: r in [0.9, 1],
three sectors of n x 2n x 2n cells, gamma = 5/3, pressure laws on both
spheres, order 2 with SP-V, to tau_1 = 0.220270 (exact radii 0.45 and
0.5). Metrics and setup in `decisions.md`, "v0.5 setups", and the script's
docstring. **The gate is met** with its entropy condition away from the
junction (Luca, 2027-01-02, Task 49c); as first worded, over all cells, it was
not.

| n, order | L1 (rate) | inner, outer radius (mean) | outer node on the junction | entropy, max (rate) | entropy, mass mean | scatter | steps |
|---|---|---|---|---|---|---|---|
| 10, 1 | 6.553e-3 | 0.44214, 0.49800 | 0.49683 | 0.1868 | 1.43e-1 | 5.50e-3 | 214 |
| 20, 1 | 4.006e-3 (0.71) | 0.44630, 0.49919 | 0.49820 | 0.0938 (0.99) | 7.13e-2 | 2.87e-3 | 433 |
| 40, 1 | 2.237e-3 (0.84) | 0.44821, 0.49964 | 0.49877 | 0.0470 (1.00) | 3.56e-2 | 1.46e-3 | 873 |
| 10, 2 | 4.599e-3 | 0.44858, 0.49877 | 0.52144 | 0.0167 | 2.98e-3 | 4.03e-2 | 223 |
| 20, 2 | 1.246e-3 (1.88) | 0.44965, 0.49974 | 0.53286 | 0.0349 (-1.06) | 8.65e-4 | 7.42e-2 | 471 |
| 40, 2 | 4.513e-4 (1.47) | 0.44991, 0.50003 | 0.56285 | **0.1504** (-2.11) | 2.81e-4 | 9.64e-2 | 1124 |

| Gate condition | Result |
|---|---|
| every run reaches tau_1 | met (no step redone) |
| L1 falls with resolution, both orders | met |
| order 2's L1 below order 1's at every resolution | met |
| radii at 40 within 1% | met: 0.40% and 0.07% (order 1), 0.02% and 0.01% (order 2) |
| order 2's entropy error at 40 <= 1e-2, at least 10 degrees from the junction | met: 0.0051 (all cells, reported: **0.1504**) |
| order 2's L1 rate above order 1's | met: 1.47 against 0.84 |

![Kidder on the eighth shell](figures/kidder_shell.png)

*The jet.* Order 2 throws a jet outward along the junction x = y =
z, where three cells meet around a line instead of four: the outer node
there is 4.3%, 6.6% and 12.6% too far out at 10, 20 and 40. The largest
entropy error is beside it (at 40, in the outermost layer, 1.3 degrees
off), and so is the largest density error (12%, 21%, 43%). It is local:
831 of 768,000 cells are above 1e-2 at 40, and the mean radii, the L1 and
the mass-mean entropy still improve with resolution. The jet lowers the
last L1 rate, 1.88 to 1.47, if it is what adds the error there (not
separated). Order 1 shows no jet by tau_1.

*What is known of the cause.* Not SP-V at 10 and 20: with no limiter the
jet is as large (`NOTES.md`, "Task 49"; not run at 40). The thesis meets
the same thing at 10 x 40, its only mesh: the junction is a mesh defect
that the compression amplifies, order 2 has less dissipation to hold it,
and its CW limiter jets by tau_1; its order-2 results are with its MM
limiter, which this code no longer has (Task 24b). Task 49c (`NOTES.md`)
confirms it at 10 and 20: the outer face is Rayleigh-Taylor unstable in the
exact flow, order 2 reproduces the exact growth rates, and with the truncation
error subtracted there is no jet. The seed falls with h while the growth of
the finest wavelength rises, so refining makes the jet worse. At least 10
degrees from the junction (94% of the mass) the entropy error is 0.0125,
0.0058 and 0.0051 at 10, 20 and 40.

*To tau_2* = 0.99 t_foc = 0.251802 (h = 0.141, exact radii 0.12696 and
0.14107; reported, not gated; `--tau2`), at 10 and 20. **Order 2 does not
get there:** the nodal solver stops converging, also in the step's
first-order redo, at t = 0.246383 (10, step 511) and 0.244383 (20, step
1560), earlier on the finer mesh. Order 1 does, with a defect at the
junction of the opposite sign, the outer node there behind the sphere:

| n, order 1 | L1 (rate) | inner, outer radius (mean) | outer node on the junction | entropy, max (rate) | scatter | steps |
|---|---|---|---|---|---|---|
| 10 | 5.031e-2 | 0.12479, 0.14258 | 0.13366 (-5.3%) | 0.5276 | 3.58e-2 | 466 |
| 20 | 2.794e-2 (0.85) | 0.12593, 0.14208 | 0.12913 (-8.5%) | 0.2553 (1.05) | 6.64e-2 | 1110 |

The thesis also has its jet at order 1 by tau_2, on 10 x 40.

## v0.1 priority order
Sod → Noh → Saltzman → Kidder → Guderley → (Sedov, LeBlanc as time allows)
