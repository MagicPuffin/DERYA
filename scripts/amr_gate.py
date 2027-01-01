#!/usr/bin/env python3
"""The v0.4 gate's AMR items (roadmap.md, "v0.4 gate"): Sod-AMR,
Woodward-Colella-AMR and Sedov-AMR against their uniform comparators, in
Lagrange mode (Task 38) and in indirect Euler mode (Task 39).

Runs hydro_run on decks/amr/ (Ao2 at T = 0.02, eps_T = 1/5, a 1-cell
buffer, stride 10, lmax 2, order-2 hydro and remap) and on the comparators;
the Euler runs are the same decks with ale.mode "euler" (remap order 2).
Lagrange mode checks:
  1. conservation: every regrid's relative change of mass, momentum and
     total energy, and of the mesh volume, at most 1e-12 (the run's summary
     line); refused coarsenings counted;
  2. Sod-AMR: L1 density at most 1.2x the uniform 200 x 4 x 4 run's, at most
     1600 cells (50% of 3200) after every regrid;
  3. Woodward-Colella: the uniform 500 x 4 x 4 reference's density spike
     within 0.005 of the paper's x = 0.764; AMR's L1 against it at most 0.5x
     the uniform 125's, at most 4000 cells after every regrid; L1 over the
     cells outside a window 0.001 wide centred on the reference's spike;
  4. Sedov-AMR: the densest cell's radius within 0.05 of 1, L1 at most 1.2x
     v0.3's uniform 120 at order 2 (3.050e-2, vv_catalog.md; 1.930e-2 until
     Task 49d put the mirror images at symmetry walls into SP-V);
  6. the thin slab, on Sod-AMR: the largest |v_z| at most 1e-11 of the
     largest speed |V| of any cell, and the densities of the z layers of
     every x-y column (its cells) within 1e-11 of their least (Task 40b);
     on Sedov-AMR and Woodward-Colella-AMR reported, not gated (Tasks 40b,
     40c), Woodward-Colella's beside the uniform 500 x 4 x 4's.
Euler mode checks:
  1. conservation, as above;
  2. Sod-AMR: L1 at most 1.2x the uniform 200 x 4 x 4 Euler run's, at most
     1600 cells after every regrid;
  3. Woodward-Colella: L1 against the Lagrangian reference below the uniform
     125 Euler run's;
  6. the thin slab, as above, on Sod and Woodward-Colella Euler-AMR (the
     latter since Task 42's FCR fix; Sedov's reported, as above).
Reported in Euler mode: the uniform Euler run's L1 against the Lagrangian
one's (the paper's Fig. 19), Woodward-Colella's Euler-AMR against
Lagrange-AMR, Sedov-AMR (shock radius, L1, symmetry; not gated).
Reported, not gated: the stride-10 run against no striding (Sod), Adiff at
T = 0.05 on each problem, the paper's RMS metric on Sod (its Fig. 20: ~3.9%),
Sedov's symmetry and cell count over time, the runtimes, the thin slab of
the other AMR runs, and |v_y| (as |v_z|) on the 1D ones. And each run's
cell-stages limited by the entropy limiter, and its steps redone at first
order (the safety net: a run that needs it is reported as FAIL, not gated;
Task 39b).

L1 as in convergence.py: sum_c |rho_c - rho(x_c)| V_c / A against the exact
solution (Sod), per unit length of slab against the radial oracle (Sedov).
Woodward-Colella has no exact solution: rho(x) is the reference's, its cells
grouped into columns of one centroid x, linear between the columns'
centroids.

Usage:
  python3 scripts/amr_gate.py [--work DIR] [--reuse] [--jobs 4] [--threads 1]
      [--modes lagrange,euler] [--skip-sedov] [--hydro-run build/src/app/hydro_run]
"""
import argparse
import concurrent.futures
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

import convergence as cv

REPO = pathlib.Path(__file__).parent.parent
DECKS = REPO / "decks" / "amr"

SEDOV_UNIFORM_120_L1 = 3.050e-2  # v0.3, order 2 (vv_catalog.md; Task 49d)
SLAB_BOUND = 1e-11               # item 6 (backlog.md, Task 40b)
WC_SPIKE_PAPER = 0.764           # paper Fig. 23
WC_WINDOW = 0.001


def variant(name, stride=None, criterion=None, euler=False):
    """A gate deck, its stride or criterion changed, or in Euler mode."""
    deck = json.loads((DECKS / f"{name}.json").read_text())
    if stride is not None:
        deck["amr"]["stride"] = stride
    if criterion is not None:
        deck["amr"]["criterion"].update(criterion)
    if euler:
        deck["ale"] = {"mode": "euler", "remap_order": 2}
    return deck


ADIFF = {"type": "adiff", "threshold": 0.05}


RUNS = {
    "sod_amr": lambda: variant("sod_amr"),
    "sod_amr_stride1": lambda: variant("sod_amr", stride=1),
    "sod_amr_adiff": lambda: variant("sod_amr", criterion=ADIFF),
    "sod_200": lambda: variant("sod_200"),
    "woodward_colella_amr": lambda: variant("woodward_colella_amr"),
    "woodward_colella_amr_adiff": lambda: variant("woodward_colella_amr", criterion=ADIFF),
    "woodward_colella_500": lambda: variant("woodward_colella_500"),
    "woodward_colella_125": lambda: variant("woodward_colella_125"),
    "sedov_amr": lambda: variant("sedov_amr"),
    "sedov_amr_adiff": lambda: variant("sedov_amr", criterion=ADIFF),
    "sod_amr_euler": lambda: variant("sod_amr", euler=True),
    "sod_amr_euler_stride1": lambda: variant("sod_amr", stride=1, euler=True),
    "sod_amr_euler_adiff": lambda: variant("sod_amr", criterion=ADIFF, euler=True),
    "sod_200_euler": lambda: variant("sod_200", euler=True),
    "woodward_colella_amr_euler": lambda: variant("woodward_colella_amr", euler=True),
    "woodward_colella_amr_euler_adiff": lambda: variant(
        "woodward_colella_amr", criterion=ADIFF, euler=True),
    "woodward_colella_125_euler": lambda: variant("woodward_colella_125", euler=True),
    "sedov_amr_euler": lambda: variant("sedov_amr", euler=True),
}
# Longest first, so that a pool of workers finishes early.
ORDER = ["sedov_amr_euler", "sedov_amr", "sedov_amr_adiff", "woodward_colella_500",
         "woodward_colella_amr_euler", "woodward_colella_amr_euler_adiff", "woodward_colella_amr",
         "woodward_colella_amr_adiff", "sod_amr_euler_stride1", "sod_amr_stride1", "sod_amr_euler",
         "sod_amr_euler_adiff", "sod_200_euler", "sod_amr", "sod_amr_adiff", "sod_200",
         "woodward_colella_125_euler", "woodward_colella_125"]
# The AMR runs of the gate's items 1-4, each mode's three.
GATED_AMR = ("sod_amr", "woodward_colella_amr", "sedov_amr", "sod_amr_euler",
             "woodward_colella_amr_euler", "sedov_amr_euler")
# Item 6's: Sod's, and Woodward-Colella Euler-AMR's since Task 42 fixed the
# remap's FCR, which parted its layers without AMR too (Task 40b, decision
# 2). Sedov's is reported (SP-V amplifies its layers' round-off without AMR,
# and neither split of its velocity factor was adopted; backlog.md, Tasks
# 40b-40c and 43), and so is
# Woodward-Colella's in Lagrange mode: the scheme reaches the bound at the
# spike by itself (the uniform 500 x 4 x 4, reported beside it; decision 3).
GATED_SLAB = ("sod_amr", "sod_amr_euler", "woodward_colella_amr_euler")
# The runs each mode's checks read (Euler's compare with Lagrangian runs).
MODES = {
    "lagrange": {n for n in ORDER if "euler" not in n},
    "euler": {n for n in ORDER if "euler" in n} | {"sod_200", "woodward_colella_500",
                                                    "woodward_colella_amr"},
}

SUMMARY = re.compile(
    r"(?P<regrids>\d+) regrids \((?P<refined>\d+) cells refined, (?P<coarsened>\d+) families "
    r"coarsened, (?P<refused>\d+) refused, (?P<held>\d+) held off non-star cells, "
    r"(?P<first_order>\d+) refined at first order; (?P<substeps>\d+) preprocessing remaps; at "
    r"most (?P<max_cells>\d+) cells after a regrid; relative changes across a regrid at most "
    r"(?P<conservation>\S+) in mass, momentum and energy, (?P<volume>\S+) in volume\)")
PROGRESS = re.compile(r"step (\d+)  t = (\S+)  dt = \S+  cells = (\d+)")
REDONE = re.compile(r"(\d+) steps? redone at first order\n")
LIMITED = re.compile(r"(\d+) cell-stages? with the velocity reconstruction set to first order "
                     r"by the entropy limiter")


def run_one(hydro_run, name, work, threads, reuse):
    deck = RUNS[name]()
    deck["output"] = {"log_every": 100}
    deck_path, dump_path, log_path = (work / f"{name}.json", work / f"{name}_dump.json",
                                      work / f"{name}.log")
    text = json.dumps(deck)
    if not (reuse and dump_path.exists() and log_path.exists() and deck_path.exists()
            and deck_path.read_text() == text):
        dump_path.unlink(missing_ok=True)
        deck_path.write_text(text)
        start = time.time()
        proc = subprocess.run([str(hydro_run), str(deck_path), str(dump_path)],
                              capture_output=True, text=True,
                              env={**os.environ, "OMP_NUM_THREADS": str(threads)})
        log_path.write_text(proc.stdout + proc.stderr + f"\nelapsed {time.time() - start:.1f} s\n")
        if proc.returncode != 0:
            return {"error": proc.stderr.strip()}
    log = log_path.read_text()
    result = {"dump": json.loads(dump_path.read_text())}
    elapsed = re.search(r"elapsed (\S+) s", log)
    result["time"] = float(elapsed.group(1)) if elapsed else None
    redone = REDONE.search(log)
    result["redone"] = int(redone.group(1)) if redone else 0
    limited = LIMITED.search(log)
    result["limited"] = int(limited.group(1)) if limited else 0
    match = SUMMARY.search(log)
    if match:
        result["amr"] = {k: float(v) if k in ("conservation", "volume") else int(v)
                         for k, v in match.groupdict().items()}
        result["cells_over_time"] = [(float(t), int(n)) for _, t, n in PROGRESS.findall(log)]
    return result


def columns(dump, key=lambda x, y: x):
    """{column key: [cell indices]}: cells grouped by centroid (to 1e-9)."""
    cells = dump["cells"]
    groups = {}
    for i, (x, y) in enumerate(zip(cells["centroid_x"], cells["centroid_y"])):
        groups.setdefault(key(round(x, 9), round(y, 9)), []).append(i)
    return groups


def thin_slab(dump):
    """Item 6's quantities: the largest |v_z| and |v_y| over the largest speed
    |V| of any cell, and the largest relative density spread among the z
    layers of one x-y column."""
    cells = dump["cells"]
    rho = cells["density"]
    spread = max((max(rho[i] for i in g) - min(rho[i] for i in g)) / min(rho[i] for i in g)
                 for g in columns(dump, key=lambda x, y: (x, y)).values())
    speed = max(math.sqrt(u * u + v * v + w * w) for u, v, w in
                zip(cells["velocity_x"], cells["velocity_y"], cells["velocity_z"]))
    return (max(abs(v) for v in cells["velocity_z"]) / speed,
            max(abs(v) for v in cells["velocity_y"]) / speed, spread)


def profile(dump):
    """rho(x) of a slab dump: its columns' mean density at their centroid x,
    linear between them."""
    rho = dump["cells"]["density"]
    pts = sorted((x, sum(rho[i] for i in g) / len(g)) for x, g in columns(dump).items())
    xs = [p[0] for p in pts]

    def at(x):
        if x <= xs[0]:
            return pts[0][1]
        if x >= xs[-1]:
            return pts[-1][1]
        k = next(i for i in range(1, len(xs)) if xs[i] >= x)
        (x0, r0), (x1, r1) = pts[k - 1], pts[k]
        return r0 + (x - x0) / (x1 - x0) * (r1 - r0)
    return at, pts


def sod_rms(dump):
    """The paper's Sod metric (Sec. 6.2, Fig. 20): the simulated density
    profile on the oracle's grid (every 0.005), RMS against the exact one,
    in % of the left state's density (1)."""
    at, _ = profile(dump)
    oracle = json.loads((REPO / "tests" / "oracle_data" / "sod.json").read_text())
    xs = oracle["x"]
    return 100 * math.sqrt(sum((at(x) - cv.sod_exact(x)) ** 2 for x in xs) / len(xs))


def wc_l1(dump, reference, spike):
    at, _ = profile(reference)
    cells, nodes = dump["cells"], dump["nodes"]
    area = (max(nodes["y"]) - min(nodes["y"])) * (max(nodes["z"]) - min(nodes["z"]))
    return sum(abs(r - at(x)) * v / area
               for x, v, r in zip(cells["centroid_x"], cells["volume"], cells["density"])
               if abs(x - spike) > WC_WINDOW / 2)


def mirror_spread(dump):
    """Sedov's diagonal symmetry: the largest density difference between a
    cell and its mirror image across x = y (cells without one at 1e-9
    skipped), and how many cells had one."""
    cells = dump["cells"]
    index = {(round(x, 9), round(y, 9), round(z, 9)): i for i, (x, y, z) in
             enumerate(zip(cells["centroid_x"], cells["centroid_y"], cells["centroid_z"]))}
    rho = cells["density"]
    worst, paired = 0.0, 0
    for (x, y, z), i in index.items():
        j = index.get((y, x, z))
        if j is None:
            continue
        paired += 1
        worst = max(worst, abs(rho[i] - rho[j]))
    return worst, paired


def selected(modes, skip_sedov=False):
    """The runs the checks of modes read (MODES), longest first."""
    wanted = set().union(*(MODES[m] for m in modes))
    return [n for n in ORDER if n in wanted and not (skip_sedov and n.startswith("sedov"))]


def run_all(hydro_run, names, work, jobs, threads, reuse):
    """{name: run_one's result} for each of names, jobs at a time, in work."""
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        futures = {n: pool.submit(run_one, hydro_run, n, work, threads, reuse) for n in names}
        return {n: f.result() for n, f in futures.items()}


def checks(r, names, modes, skip_sedov=False):
    """The gate's checks of modes on the results r of names (run_all's):
    (whether the gated ones pass, the lines that report every check)."""
    lines = []
    ok = True

    def check(label, passed, gated=True):
        nonlocal ok
        if gated:
            ok = ok and passed
        lines.append(f"  [{'PASS' if passed else 'FAIL'}{'' if gated else ', reported'}] {label}")

    failed = [n for n in names if "error" in r[n]]
    for n in failed:
        lines.append(f"{n}: FAILED: {r[n]['error']}")
        ok = False

    def stats(n):
        a = r[n].get("amr")
        if a is None:
            return ""
        return (f"{a['regrids']} regrids, {a['refined']} refined, {a['coarsened']} coarsened, "
                f"{a['refused']} refused, {a['held']} held, {a['first_order']} at first order, "
                f"at most {a['max_cells']} cells")

    lines.append("1. Conservation across every regrid (relative 1e-12)")
    for n in names:
        if n in failed or "amr" not in r[n]:
            continue
        a = r[n]["amr"]
        check(f"{n}: mass, momentum, energy {a['conservation']:.1e}, volume {a['volume']:.1e}; "
              f"{stats(n)}", a["conservation"] <= 1e-12 and a["volume"] <= 1e-12,
              gated=n in GATED_AMR)

    def l1(n, exact):
        return cv.l1_density_error(r[n]["dump"], exact)

    def sedov(names_gated):
        for n, gated in names_gated:
            if n in failed:
                continue
            d = r[n]["dump"]
            a = cv.radial_l1_density_error(d, cv.sedov_exact)
            shock = cv.densest_radius(d)
            check(f"{n}: shock radius {shock:.4f} (within 0.05 of 1)", abs(shock - 1) <= 0.05,
                  gated=gated)
            check(f"{n}: L1 {a:.4e} against uniform 120's {SEDOV_UNIFORM_120_L1:.4e}: "
                  f"{a / SEDOV_UNIFORM_120_L1:.3f}x (at most 1.2x)",
                  a <= 1.2 * SEDOV_UNIFORM_120_L1, gated=gated)
            worst, paired = mirror_spread(d)
            spread = cv.symmetry_spread(d, 0.01, shock)
            check(f"{n}: diagonal symmetry: largest |rho - rho(mirror)| {worst:.2e} over "
                  f"{paired} cells; radial-bin spread {spread:.3e}", True, gated=False)
            counts = r[n]["cells_over_time"]
            if counts:
                sample = counts[:: max(1, len(counts) // 8)]
                check(f"{n}: cells over time " +
                      ", ".join(f"t={t:.2f}: {c}" for t, c in sample) +
                      f"; final {len(d['cells']['density'])}", True, gated=False)

    lagrange, euler = "lagrange" in modes, "euler" in modes
    if lagrange and not {"sod_amr", "sod_200"} & set(failed):
        lines.append("2. Sod-AMR (base 50 x 1 x 1, finest 200 x 4 x 4)")
        u = l1("sod_200", cv.sod_exact)
        a = l1("sod_amr", cv.sod_exact)
        check(f"L1 {a:.4e} against uniform {u:.4e}: {a / u:.3f}x (at most 1.2x)", a <= 1.2 * u)
        check(f"at most {r['sod_amr']['amr']['max_cells']} cells after a regrid (at most 1600)",
              r["sod_amr"]["amr"]["max_cells"] <= 1600)
        for n in ("sod_amr_stride1", "sod_amr_adiff"):
            if n not in failed:
                b = l1(n, cv.sod_exact)
                check(f"{n}: L1 {b:.4e} ({b / a:.3f}x stride 10 Ao2, {b / u:.3f}x uniform); "
                      f"{stats(n)}", True, gated=False)
        for n in ("sod_200", "sod_amr", "sod_amr_adiff"):
            if n not in failed:
                check(f"{n}: the paper's RMS metric {sod_rms(r[n]['dump']):.2f}% "
                      f"(Fig. 20: Lagrange-AMR ~3.9%)", True, gated=False)

    wc = ("woodward_colella_500", "woodward_colella_amr", "woodward_colella_125")
    if lagrange and not set(wc) & set(failed):
        lines.append("3. Woodward-Colella (reference uniform 500 x 4 x 4)")
        ref = r["woodward_colella_500"]["dump"]
        _, pts = profile(ref)
        spike = max(pts, key=lambda p: p[1])[0]
        check(f"reference spike at x = {spike:.4f} (paper {WC_SPIKE_PAPER}, within 0.005)",
              abs(spike - WC_SPIKE_PAPER) <= 0.005)
        a = wc_l1(r["woodward_colella_amr"]["dump"], ref, spike)
        u = wc_l1(r["woodward_colella_125"]["dump"], ref, spike)
        check(f"Lagrange-AMR L1 {a:.4e} against uniform 125's {u:.4e}: {a / u:.3f}x "
              f"(at most 0.5x)", a <= 0.5 * u)
        cells = r["woodward_colella_amr"]["amr"]["max_cells"]
        check(f"at most {cells} cells after a regrid (at most 4000)", cells <= 4000)
        if "woodward_colella_amr_adiff" not in failed:
            b = wc_l1(r["woodward_colella_amr_adiff"]["dump"], ref, spike)
            check(f"Adiff at 0.05: L1 {b:.4e} ({b / u:.3f}x uniform 125); "
                  f"{stats('woodward_colella_amr_adiff')}", True, gated=False)

    if lagrange and not skip_sedov and "sedov_amr" not in failed:
        lines.append("4. Sedov-AMR (base 30 x 30 x 1, finest in-plane 120)")
        sedov([("sedov_amr", True), ("sedov_amr_adiff", False)])

    if euler and not {"sod_amr_euler", "sod_200_euler", "sod_200"} & set(failed):
        lines.append("2. Sod Euler-AMR (base 50 x 1 x 1, finest 200 x 4 x 4)")
        u = l1("sod_200_euler", cv.sod_exact)
        a = l1("sod_amr_euler", cv.sod_exact)
        lag = l1("sod_200", cv.sod_exact)
        check(f"L1 {a:.4e} against uniform Euler {u:.4e}: {a / u:.3f}x (at most 1.2x)",
              a <= 1.2 * u)
        cells = r["sod_amr_euler"]["amr"]["max_cells"]
        check(f"at most {cells} cells after a regrid (at most 1600)", cells <= 1600)
        check(f"uniform Euler L1 {u:.4e} against uniform Lagrange {lag:.4e}: {u / lag:.3f}x "
              f"(Fig. 19: Euler above Lagrange)", u > lag, gated=False)
        for n in ("sod_amr_euler_stride1", "sod_amr_euler_adiff"):
            if n not in failed:
                b = l1(n, cv.sod_exact)
                check(f"{n}: L1 {b:.4e} ({b / a:.3f}x stride 10 Ao2, {b / u:.3f}x uniform "
                      f"Euler); {stats(n)}", True, gated=False)
        for n in ("sod_200_euler", "sod_amr_euler", "sod_amr_euler_adiff"):
            if n not in failed:
                check(f"{n}: the paper's RMS metric {sod_rms(r[n]['dump']):.2f}% "
                      f"(Fig. 20: Euler-AMR ~4.9%)", True, gated=False)

    wc = ("woodward_colella_500", "woodward_colella_amr_euler", "woodward_colella_125_euler")
    if euler and not set(wc) & set(failed):
        lines.append("3. Woodward-Colella Euler-AMR (reference uniform 500 x 4 x 4 Lagrangian)")
        ref = r["woodward_colella_500"]["dump"]
        _, pts = profile(ref)
        spike = max(pts, key=lambda p: p[1])[0]
        a = wc_l1(r["woodward_colella_amr_euler"]["dump"], ref, spike)
        u = wc_l1(r["woodward_colella_125_euler"]["dump"], ref, spike)
        check(f"Euler-AMR L1 {a:.4e} against uniform 125 Euler's {u:.4e}: {a / u:.3f}x "
              f"(below 1x)", a < u)
        check(f"at most {r['woodward_colella_amr_euler']['amr']['max_cells']} cells after a "
              f"regrid (8000 at the finest level)", True, gated=False)
        if "woodward_colella_amr" not in failed:
            b = wc_l1(r["woodward_colella_amr"]["dump"], ref, spike)
            check(f"Euler-AMR against Lagrange-AMR (L1 {b:.4e}): {a / b:.2f}x "
                  f"(the paper: \"much higher\")", True, gated=False)
        if "woodward_colella_amr_euler_adiff" not in failed:
            b = wc_l1(r["woodward_colella_amr_euler_adiff"]["dump"], ref, spike)
            check(f"Adiff at 0.05: L1 {b:.4e} ({b / u:.3f}x uniform 125 Euler); "
                  f"{stats('woodward_colella_amr_euler_adiff')}", True, gated=False)

    if euler and not skip_sedov and "sedov_amr_euler" not in failed:
        lines.append("4. Sedov Euler-AMR (reported, not gated)")
        sedov([("sedov_amr_euler", False)])

    lines.append(f"6. Thin slab: |v_z| at most {SLAB_BOUND:.0e} of the largest speed, the z "
                 f"layers of every x-y column within {SLAB_BOUND:.0e} in density")
    for n in names:
        # The uniform 500 x 4 x 4 too: the scheme's own spread at
        # Woodward-Colella-AMR's finest cells, without AMR.
        reference = n == "woodward_colella_500"
        if n in failed or ("amr" not in r[n] and not reference):
            continue
        vz, vy, spread = thin_slab(r[n]["dump"])
        one_d = not n.startswith("sedov")
        check(f"{n}" + (" (uniform, no AMR)" if reference else "") + f": |v_z| {vz:.1e}" +
              (f" (|v_y| {vy:.1e})" if one_d else "") +
              f", z-layer density spread {spread:.1e}",
              vz <= SLAB_BOUND and spread <= SLAB_BOUND, gated=n in GATED_SLAB)

    limited = [n for n in names if n not in failed and r[n]["limited"]]
    lines.append("Entropy limiter: cell-stages with the velocity reconstruction set to first "
                 "order (decisions.md, \"Second-order extension\")")
    for n in limited:
        check(f"{n}: {r[n]['limited']}", True, gated=False)
    if not limited:
        check("none in any run", True, gated=False)
    redone = [n for n in names if n not in failed and r[n]["redone"]]
    lines.append("Second-order steps redone at first order (decisions.md, \"Numerical "
                 "failure policy\": a safety net, no run should need it)")
    for n in redone:
        check(f"{n}: {r[n]['redone']}", False, gated=False)
    if not redone:
        check("none in any run", True, gated=False)
    return ok, lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--work", type=pathlib.Path, default=None,
                        help="keep the decks, logs and dumps here")
    parser.add_argument("--reuse", action="store_true",
                        help="with --work: read a run whose deck is unchanged there")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--threads", type=int, default=1, help="OMP_NUM_THREADS of each run")
    parser.add_argument("--modes", default="lagrange,euler",
                        help="comma-separated: lagrange, euler (each mode's runs and checks)")
    parser.add_argument("--skip-sedov", action="store_true")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    args = parser.parse_args()
    modes = args.modes.split(",")
    if not modes or not set(modes) <= set(MODES):
        parser.error(f"--modes: expected a list of {', '.join(MODES)}")
    names = selected(modes, args.skip_sedov)
    with tempfile.TemporaryDirectory() as tmp:
        work = (args.work or pathlib.Path(tmp)).resolve()
        work.mkdir(parents=True, exist_ok=True)
        r = run_all(args.hydro_run, names, work, args.jobs, args.threads, args.reuse)
    ok, lines = checks(r, names, modes, args.skip_sedov)
    print("\n".join(lines))
    print("Runtimes (OMP_NUM_THREADS={}, jobs={}): ".format(args.threads, args.jobs) +
          ", ".join(f"{n} {r[n]['time']:.0f} s" for n in names
                    if "error" not in r[n] and r[n].get("time") is not None))
    print(f"gate (items 1-4 and 6, {' and '.join(modes)}):", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
