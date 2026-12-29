#!/usr/bin/env python3
"""The v0.5 gate's item 1 (roadmap.md, "v0.5 gate"; DoD item 2): v0.3's
cylindrical problems in 3D, on 4 z layers of the radial cell size.

Runs Kidder at 10/20/40 (the forest) and Guderley at 50/100 to t = 0.9 (the
structured mesh, for its axis) at both orders (order 2 with SP-V), each on
its v0.3 slab, decks/convergence/<problem>_<n>.json, and on 4 layers,
<problem>_z4_<n>.json (the slab's deck with 4 cells in z, each the slab's
thickness), measured by convergence.py. A cylindrical flow is z-invariant,
so in exact arithmetic the 4-layer run is the slab run (decisions.md, "v0.5
setups"). Checks:
  1. Kidder (gated): every gated v0.3 number of each 4-layer run (the L1
     and its rates, the inner and outer radii, order 2's entropy) equal to
     the slab run's at the digits vv_catalog.md prints, and the slab run's
     equal to those printed digits, so the table is this build's. v0.3's
     Kidder bounds then hold in 3D; convergence.py's v0.3 gate is run on
     the 4-layer runs too.
  2. Guderley (reported): the same, for its L1 at t = 0.6 and 0.9, their
     rates and the converging shock's radius at t = 0.6.
Reported for both: each number's relative difference between the 4-layer
and slab runs, unrounded; the steps, order 1's Kidder entropy, Guderley's
trajectory, peak density and ring spread (convergence.py's), compared the
same way; item 6's quantities on the 4-layer runs, the largest |v_z| over
the largest speed |V| and the largest relative density spread over the z
layers of one column, worst over the run's dumps, against v0.4's 1e-11
(not gated in v0.5: SP-V amplifies round-off at a speed maximum, Task 43);
and each run's steps redone at first order and entropy-limited
cell-stages, from its log.

--meshes, --problems, --sizes and --orders select part of the runs (the
comparisons need both meshes); with --work DIR --reuse, a run whose deck
and dump are already in DIR is read, not run again, so several selections
can run side by side into one DIR and a last call reads them all. Runs are
independent and go in parallel (--jobs), costliest first, each with
OMP_NUM_THREADS=--threads (default: the environment's, else 1). Guderley
100 at order 2 on 4 layers is most of the cost (2.5 h at 2 threads beside
the other runs, Task 45). Run on demand, not from ctest.

Usage:
  python3 scripts/cylindrical_3d.py [--problems kidder guderley] [--sizes N ...]
      [--orders 1 2] [--meshes slab z4] [--jobs 4] [--threads 1]
      [--work DIR [--reuse]] [--hydro-run build/src/app/hydro_run]
"""
import argparse
import concurrent.futures
import json
import math
import os
import pathlib
import re
import sys
import tempfile

import convergence as cv

REPO = pathlib.Path(__file__).parent.parent
SIZES = {"kidder": [10, 20, 40], "guderley": [50, 100]}
LAYERS = 4
SLAB_BOUND = 1e-11  # v0.4's item 6 (backlog.md, Task 40b), reported here

# The digits vv_catalog.md prints for the slabs ("v0.3 convergence" and the
# Kidder and Guderley sections), as printed; a rate is the one from the
# next coarser mesh.
PRINTED = {
    ("kidder", 10, 1): {"l1": "6.780e-03", "inner": "0.43938", "outer": "0.49651",
                        "entropy": "0.360", "steps": "221"},
    ("kidder", 20, 1): {"l1": "3.842e-03", "rate": "0.82", "inner": "0.44478",
                        "outer": "0.49834", "entropy": "0.180", "steps": "450"},
    ("kidder", 40, 1): {"l1": "2.090e-03", "rate": "0.88", "inner": "0.44741",
                        "outer": "0.49919", "entropy": "0.090", "steps": "910"},
    ("kidder", 10, 2): {"l1": "2.836e-03", "inner": "0.44907", "outer": "0.49913",
                        "entropy": "0.0195", "steps": "227"},
    ("kidder", 20, 2): {"l1": "8.276e-04", "rate": "1.78", "inner": "0.44977",
                        "outer": "0.49978", "entropy": "0.0100", "steps": "456"},
    ("kidder", 40, 2): {"l1": "2.315e-04", "rate": "1.84", "inner": "0.44994",
                        "outer": "0.49995", "entropy": "0.0050", "steps": "915"},
    ("guderley", 50, 1): {"l1": "9.633e-02", "l1_late": "1.828e-01", "shock": "0.2617",
                          "steps": "3519"},
    ("guderley", 100, 1): {"l1": "5.208e-02", "rate": "0.89", "l1_late": "1.041e-01",
                           "rate_late": "0.81", "shock": "0.2623", "steps": "14061"},
    ("guderley", 50, 2): {"l1": "8.511e-02", "l1_late": "1.209e-01", "shock": "0.2556",
                          "steps": "3930"},
    ("guderley", 100, 2): {"l1": "4.968e-02", "rate": "0.78", "l1_late": "6.155e-02",
                           "rate_late": "0.97", "shock": "0.2584", "steps": "15044"},
}
# Each number's printed format, and the gated ones (v0.5 gate, item 1).
FORMATS = {"l1": ".3e", "rate": ".2f", "inner": ".5f", "outer": ".5f", "steps": "d",
           "l1_late": ".3e", "rate_late": ".2f", "shock": ".4f", "trajectory": ".4f",
           "peak": ".2f", "spread": ".2f"}
KEYS = {"kidder": ["l1", "rate", "inner", "outer", "entropy", "steps"],
        "guderley": ["l1", "rate", "l1_late", "rate_late", "shock", "trajectory", "peak",
                     "spread", "steps"]}
GATED = {"kidder": {"l1", "rate", "inner", "outer", "entropy"}}

REDONE = re.compile(r"(\d+) steps? redone at first order")
LIMITED = re.compile(r"(\d+) cell-stages? with the velocity reconstruction set to first order "
                     r"by the entropy limiter")


def family(problem, mesh):
    return problem if mesh == "slab" else f"{problem}_{mesh}"


def fmt(problem, key, order):
    if key == "entropy":  # order 1's 0.360, order 2's 0.0195 (vv_catalog.md)
        return ".3f" if order == 1 else ".4f"
    return FORMATS[key]


def gated(problem, key, order):
    return key in GATED.get(problem, ()) and (key != "entropy" or order == 2)


def numbers(results, problem, sizes, i, order):
    """{key: value} of one run (convergence.run_one's, its rates from the next
    coarser mesh), or None if it did not run or failed."""
    r = results.get((problem, sizes[i], order))
    if r is None or "error" in r:
        return None

    def rate(key):
        if i and (problem, sizes[i - 1], order) not in results:
            return None
        return cv.rate(results, problem, sizes, i, order, key)

    out = {"l1": r["l1"], "rate": rate("l1"), "steps": r["steps"]}
    if problem == "kidder":
        out.update(inner=r["radii"][0], outer=r["radii"][1], entropy=r["entropy"])
    if problem == "guderley":
        out.update({k: r.get(k) for k in ("l1_late", "shock", "trajectory", "peak", "spread")})
        out["rate_late"] = rate("l1_late")
    return out


def z_columns(dump, layers, mesh, tol=1e-7):
    """The cells grouped into columns of one (x, y). On the structured mesh by
    its numbering, i + nx (j + ny k), so layers that drift apart stay in their
    column; on the forest by centroid: cells within ~tol of each other in x
    and y join (union-find over buckets of side tol, so a column whose layers
    differ by round-off is not split at a bucket's edge; columns are ~1e-4
    apart or more). Each column must hold `layers` cells."""
    cells = dump["cells"]
    if mesh.get("producer", "structured") == "structured":
        nx, ny, nz = mesh["cells"]
        if nz != layers or len(cells["density"]) != nx * ny * nz:
            raise ValueError(f"{len(cells['density'])} cells, not {nx} x {ny} x {layers}")
        return [[c + nx * ny * k for k in range(layers)] for c in range(nx * ny)]
    parent = list(range(len(cells["density"])))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    buckets = {}
    for i, (x, y) in enumerate(zip(cells["centroid_x"], cells["centroid_y"])):
        bx, by = math.floor(x / tol), math.floor(y / tol)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j in buckets.get((bx + dx, by + dy), ()):
                    parent[find(i)] = find(j)
        buckets.setdefault((bx, by), []).append(i)
    groups = {}
    for i in range(len(parent)):
        groups.setdefault(find(i), []).append(i)
    sizes = {len(g) for g in groups.values()}
    if sizes != {layers}:
        raise ValueError(f"columns of {sorted(sizes)} cells, not {layers}")
    return list(groups.values())


def layer_symmetry(dump, layers, mesh):
    """Item 6's quantities: the largest |v_z| over the largest speed |V| of
    any cell, and the largest relative density spread among the z layers of
    one column (amr_gate.py's thin_slab)."""
    cells = dump["cells"]
    rho = cells["density"]
    spread = max((max(rho[i] for i in g) - min(rho[i] for i in g)) / min(rho[i] for i in g)
                 for g in z_columns(dump, layers, mesh))
    speed = max(math.sqrt(u * u + v * v + w * w) for u, v, w in
                zip(cells["velocity_x"], cells["velocity_y"], cells["velocity_z"]))
    return max(abs(w) for w in cells["velocity_z"]) / speed, spread


def run_dumps(work, fam, n, order):
    """Every dump of one run in work (its intermediate ones and the final),
    as convergence.run_one names them."""
    deck = json.loads((work / f"{fam}_{n}_o{order}.json").read_text())
    paths = [pathlib.Path(d["path"]) for d in deck.get("output", {}).get("dumps", [])]
    return paths + [work / f"{fam}_{n}_o{order}_dump.json"]


def log_counts(work, fam, n, order):
    """(steps redone at first order, entropy-limited cell-stages) from the
    run's log, or None if no log was kept."""
    log = work / f"{fam}_{n}_o{order}.log"
    if not log.exists():
        return None
    text = log.read_text()
    return tuple(int(m.group(1)) if m else 0 for m in (REDONE.search(text), LIMITED.search(text)))


def run_all(hydro_run, problems, sizes, orders, meshes, work, jobs, reuse):
    """{mesh: {(problem, n, order): convergence.run_one's result}}."""
    keys = [(m, p, n, o) for m in meshes for p in problems for n in sizes[p] for o in orders]
    results = {m: {} for m in meshes}
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(cv.run_one, hydro_run, p, n, o, work, "sp-v", reuse,
                               family(p, m)): (m, p, n, o)
                   for m, p, n, o in sorted(keys, key=lambda k: -cv.cost(*k[1:])
                                            * (LAYERS if k[0] != "slab" else 1))}
        for future in concurrent.futures.as_completed(futures):
            m, p, n, o = futures[future]
            results[m][(p, n, o)] = future.result()
    return results


def report(results, problems, sizes, orders, work):
    """The comparison lines and the gate: (passed, lines)."""
    ok, lines = True, []
    slab, z4 = results.get("slab", {}), results.get("z4", {})
    for problem in problems:
        ns = sizes[problem]
        lines.append(f"{problem}: key, slab, {LAYERS} layers, printed in vv_catalog.md, relative "
                     f"difference {LAYERS} layers - slab")
        for o in orders:
            for i, n in enumerate(ns):
                a, b = numbers(slab, problem, ns, i, o), numbers(z4, problem, ns, i, o)
                for mesh, r in (("slab", slab), ("z4", z4)):
                    run = r.get((problem, n, o))
                    if run is not None and "error" in run:
                        ok = ok and problem not in GATED
                        lines.append(f"  {n} order {o}, {mesh}: FAILED, "
                                     f"{run['error'].splitlines()[-1][:100]}")
                printed = PRINTED.get((problem, n, o), {})
                for key in KEYS[problem]:
                    va, vb = (None if x is None else x.get(key) for x in (a, b))
                    if va is None and vb is None:
                        continue
                    f = fmt(problem, key, o)
                    sa, sb = (None if v is None else format(v, f) for v in (va, vb))
                    want = printed.get(key)
                    diff = ""
                    if va is not None and vb is not None:
                        diff = f"{abs(vb - va) / abs(va) if va else abs(vb):.1e}"
                    marks = []
                    if sa is not None and sb is not None and sa != sb:
                        marks.append(f"{LAYERS} layers differ from the slab")
                    if want is not None and sa is not None and sa != want:
                        marks.append("slab differs from vv_catalog.md")
                    if want is not None and sb is not None and sb != want:
                        marks.append(f"{LAYERS} layers differ from vv_catalog.md")
                    if gated(problem, key, o) and (sb is None or (sa is None and want is None)):
                        marks.append("not compared")
                    if marks:
                        ok = ok and not gated(problem, key, o)
                    label = ("gated" if gated(problem, key, o) else "reported") if marks else ""
                    lines.append(f"  {n:>4} o{o} {key:<10} {sa or '-':>10} {sb or '-':>10} "
                                 f"{want or '':>10} {diff:>8}"
                                 + (f"  {label}: " + "; ".join(marks) if marks else ""))
        for o in orders:
            for n in ns:
                for mesh, r in (("slab", slab), ("z4", z4)):
                    run = r.get((problem, n, o))
                    if run is None or "error" in run:
                        continue
                    fam = family(problem, mesh)
                    counts = log_counts(work, fam, n, o)
                    took = "" if run["time"] is None else f", {run['time']:.0f} s"
                    extra = ("" if counts is None else
                             f", {counts[0]} steps redone at first order, {counts[1]} "
                             f"entropy-limited cell-stages")
                    if mesh != "slab":
                        grid = json.loads((work / f"{fam}_{n}_o{o}.json").read_text())["mesh"]
                        worst = [layer_symmetry(json.loads(p.read_text()), LAYERS, grid)
                                 for p in run_dumps(work, fam, n, o)]
                        vz, spread = (max(w[k] for w in worst) for k in (0, 1))
                        within = "within" if max(vz, spread) <= SLAB_BOUND else "above"
                        extra += (f"; over {len(worst)} dump{'s' * (len(worst) > 1)} |v_z| "
                                  f"{vz:.1e} of max |V|, "
                                  f"z-layer density spread {spread:.1e} ({within} "
                                  f"{SLAB_BOUND:.0e}, reported)")
                    lines.append(f"  {fam} {n} order {o}{took}{extra}")
        if (problem == "kidder" and set(orders) == {1, 2} and ns == SIZES[problem]
                and all((problem, n, o) in z4 for n in ns for o in orders)):
            gate_ok, notes = cv.check_gate(z4, [problem], {problem: ns}, orders)
            ok = ok and gate_ok
            lines += [f"  {LAYERS} layers, " + note for note in notes]
            lines.append(f"  {LAYERS} layers, v0.3's Kidder gate (convergence.py): "
                         + ("PASS" if gate_ok else "FAIL"))
    return ok, lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--problems", nargs="+", choices=list(SIZES), default=list(SIZES))
    parser.add_argument("--sizes", type=int, nargs="+", default=None,
                        help="cells in r (Kidder, default 10 20 40) or on r in [0, 2] "
                             "(Guderley, default 50 100)")
    parser.add_argument("--orders", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument("--meshes", nargs="+", choices=["slab", "z4"], default=["slab", "z4"])
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--threads", type=int, default=None,
                        help="OMP_NUM_THREADS of each run (default: the environment's, else 1)")
    parser.add_argument("--work", type=pathlib.Path, default=None,
                        help="keep the decks, dumps and logs here instead of a temporary "
                             "directory")
    parser.add_argument("--reuse", action="store_true",
                        help="with --work: read the dump of a run whose deck is unchanged "
                             "there instead of running it again")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    args = parser.parse_args()
    if args.reuse and args.work is None:
        parser.error("--reuse needs --work")
    if args.threads is not None:
        os.environ["OMP_NUM_THREADS"] = str(args.threads)
    os.environ.setdefault("OMP_NUM_THREADS", "1")  # the jobs fill the cores

    sizes = {p: args.sizes or SIZES[p] for p in args.problems}
    with tempfile.TemporaryDirectory() as tmp:
        work = (args.work or pathlib.Path(tmp)).resolve()
        work.mkdir(parents=True, exist_ok=True)
        results = run_all(args.hydro_run.resolve(), args.problems, sizes, args.orders,
                          args.meshes, work, args.jobs, args.reuse)
        ok, lines = report(results, args.problems, sizes, args.orders, work)
    print("\n".join(lines))
    print(f"gate (v0.5 item 1: Kidder's gated numbers on {LAYERS} layers equal to the slab's at "
          "vv_catalog.md's digits; Guderley reported):", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
