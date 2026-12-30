#!/usr/bin/env python3
"""The v0.5 gate's spherical problems in 3D (roadmap.md, "v0.5 gate"): Sedov
on the cube (item 6, thesis Sec. 3.5), reported, not gated.

Runs decks/spherical/sedov_cube_<n>.json ([0, 1.2]^3 in n^3 cells on the
brick forest, E = 0.106384 in the origin cell, walls on all six sides, t = 1)
at 20 and 40 at both orders (order 2 with SP-V), 40 in Euler mode (order 2,
remap order 2), and 80 at order 2 only (--sizes 80, ~6.5 h at two threads,
run once). Measured against ExactPack's spherical Sedov,
tests/oracle_data/sedov_sphere.json
(eblast 0.851072 for the full sphere: shock at r = 1, rho = 6 behind it),
with v0.3's metrics in 3D (decisions.md, "v0.5 setups"), r = |x_c| the
radius of the cell's centroid (the mean of its nodes):
  - L1 = sum_c |rho_c - rho(r_c)| V_c over the cube's volume (not per unit
    length, so not comparable with the 2D tables), its rate from the next
    coarser mesh;
  - the shock radius, the densest cell's; the peak density;
  - the radial-bin spread: the largest max - min of density over the cells
    of one radial bin of one cell's width, over the bins behind the shock;
  - the permutation error: the mesh maps onto itself under the six
    permutations of (x, y, z), so each cell is matched with its images by
    centroid (to 1e-8 of the radius) and the largest relative density
    difference (max - min) / min over a cell's images is reported, with the
    cells that have no image counted. A Lagrangian run's cells are matched
    by their centroids at t = 0, from a one-step run of the same deck to t
    = 1e-14 (the forest's cell and node order depends only on the mesh);
  - the axis rows against the diagonal: the rows of cells along the three
    axes (centroids at t = 0 one half-cell from two of the planes) and along
    the diagonal x = y = z, each one's peak density and the radius of its
    densest cell;
  - the thesis's node crossing along the axes and non-convex cells at 45
    degrees (its Figs. 3.13-3.14), on the Lagrangian runs: each node's place
    in the brick's lattice of nodes, from the same t = 0 run; on each
    symmetry plane (x, y, z = 0), the quadrilateral faces with a corner of
    non-positive turn (non-convex) and those with two (crossed, a bowtie);
    and the cells with a non-positive corner volume, the triple product of
    the three edges at a corner. Each is located by its angle from the
    nearest axis (in its plane, or in 3D) and radius.
Euler's permutation error is reported beside the Lagrangian run's at 40,
order 2: more than 10x it opens a task (as Task 42). And each run's steps,
wall time, steps redone at first order and entropy-limited cell-stages, and
in Euler mode the remaps and the FCR's counters, from its log.

With --plot PNG, the radial density of each Lagrangian run against the
exact one and its mesh on the plane z = 0 (the thesis's Figs. 3.13-3.14).
--sizes and --orders select part of the runs, --euler / --no-euler the
Euler run; with --work DIR --reuse, a run whose deck and dump are already in
DIR is read, not run again, so selections can run side by side into one
DIR and a last call reads them all. Runs are independent and go in parallel
(--jobs), costliest first, each with OMP_NUM_THREADS=--threads (default:
the environment's, else 1). Exit status 0 iff every run reached t = 1. Run
on demand, not from ctest.

Usage:
  python3 scripts/spherical_3d.py [--sizes 20 40] [--orders 1 2] [--euler | --no-euler]
      [--jobs 4] [--threads 1] [--work DIR [--reuse]] [--plot PNG]
      [--hydro-run build/src/app/hydro_run]
"""
import argparse
import concurrent.futures
import itertools
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time

import numpy as np

REPO = pathlib.Path(__file__).parent.parent
DECKS = REPO / "decks" / "spherical"
ORACLE = REPO / "tests" / "oracle_data" / "sedov_sphere.json"
# The runs, (n, order, Euler mode): the thesis's 20^3 and 40^3 at both
# orders, 40^3 in Euler mode, 80^3 at order 2 (decisions.md, "v0.5 setups").
CASES = [(20, 1, False), (20, 2, False), (40, 1, False), (40, 2, False), (40, 2, True),
         (80, 2, False)]
SIZES = [20, 40]
EULER_SIZE = 40
# The t = 0 run: one step. The nodal solver gives the spike's nodes a
# velocity ~P / (rho c) at once (50 at 80^3), so they move ~50 t.
REF_T = 1e-14
MATCH_TOL = 1e-8        # of the radius (decisions.md, "v0.5 setups")
EULER_FACTOR = 10.0     # roadmap.md, v0.5 gate item 6
PERMS = list(itertools.permutations(range(3)))

REDONE = re.compile(r"(\d+) steps? redone at first order")
LIMITED = re.compile(r"(\d+) cell-stages? with the velocity reconstruction set to first order "
                     r"by the entropy limiter")
FCR = re.compile(r"(\d+) remaps \(FCR: (\d+) faces limited, (\d+) cells' mass and momentum "
                 r"limited by the corrected energy, (\d+) zeroed\)")
ELAPSED = re.compile(r"elapsed (\S+) s")


def sedov_exact():
    """rho(r) of the oracle, vectorized: linear between samples on either
    side of the shock, a point between the last sample behind it and the
    shock taking that sample (and ahead, the first sample ahead), as
    convergence.oracle_profile."""
    oracle = json.loads(ORACLE.read_text())
    xs, fs = np.array(oracle["x"]), np.array(oracle["density"])
    jump = oracle["jumps"][0]
    behind = xs < jump

    def rho(r):
        r = np.asarray(r)
        return np.where(r < jump, np.interp(r, xs[behind], fs[behind]),
                        np.interp(r, xs[~behind], fs[~behind]))
    return rho


def run_name(n, order, euler):
    return f"sedov_cube_{n}_o{order}" + ("_euler" if euler else "")


def make_deck(n, order, euler, t_end=None):
    deck = json.loads((DECKS / f"sedov_cube_{n}.json").read_text())
    deck["scheme"] = {"order": order}
    if order == 2:
        deck["scheme"]["limiter"] = "sp-v"
    if euler:
        deck["ale"] = {"mode": "euler", "remap_order": 2}
    if t_end is not None:
        deck["time"]["t_end"] = t_end
    deck["output"] = {"log_every": 100}
    return deck


def run_deck(hydro_run, deck, name, work, reuse):
    """Runs deck as work/<name>.json into <name>_dump.json, its log (stdout,
    stderr and the wall time) in <name>.log, unless reuse finds both from
    this very deck. Returns the log's text and the dump path, or raises."""
    deck_path, dump_path, log_path = (work / f"{name}.json", work / f"{name}_dump.json",
                                      work / f"{name}.log")
    text = json.dumps(deck)
    if not (reuse and dump_path.exists() and log_path.exists() and deck_path.exists()
            and deck_path.read_text() == text):
        dump_path.unlink(missing_ok=True)
        deck_path.write_text(text)
        start = time.time()
        # The log is written as the run goes (line-buffered), to follow a long run.
        with open(log_path, "w") as log:
            proc = subprocess.run(["stdbuf", "-oL", str(hydro_run), str(deck_path),
                                   str(dump_path)], stdout=log, stderr=subprocess.STDOUT)
            log.write(f"\nelapsed {time.time() - start:.1f} s\n")
        if proc.returncode != 0:
            raise RuntimeError(log_path.read_text().strip())
    return log_path.read_text(), dump_path


def load(dump_path):
    """The dump's cells and nodes as numpy arrays, and its t and steps."""
    dump = json.loads(pathlib.Path(dump_path).read_text())
    out = {k: np.array(v) for k, v in dump["cells"].items()}
    out.update({"node_" + k: np.array(v) for k, v in dump["nodes"].items()})
    out["t"], out["steps"] = dump["t"], dump["steps"]
    return out


def centroids(d):
    return np.stack([d["centroid_x"], d["centroid_y"], d["centroid_z"]], axis=1)


def permutation_images(c, tol):
    """For each of the five permutations of (x, y, z) other than the
    identity, each cell's image: the cell whose centroid is the permuted
    centroid c[:, p], the centroids compared rounded to tol; -1 where there
    is none."""
    keys = np.round(c / tol).astype(np.int64)
    index = {k: i for i, k in enumerate(map(tuple, keys))}
    return [np.array([index.get(k, -1) for k in map(tuple, keys[:, list(p)])])
            for p in PERMS[1:]]


def permutation_error(rho, images):
    """The largest (max - min) / min of density over a cell and its images,
    and the number of cells without an image under some permutation."""
    lo, hi, missing = rho.copy(), rho.copy(), np.zeros(len(rho), bool)
    for img in images:
        ok = img >= 0
        missing |= ~ok
        lo[ok] = np.minimum(lo[ok], rho[img[ok]])
        hi[ok] = np.maximum(hi[ok], rho[img[ok]])
    return float(np.max((hi - lo) / lo)), int(missing.sum())


def radial_bin_spread(r, rho, width, behind):
    """v0.3's symmetry spread (convergence.symmetry_spread) at r = |x_c|: the
    largest max - min of density over one bin [k width, (k + 1) width), over
    the bins wholly inside r < behind."""
    k = np.floor(r / width).astype(np.int64)
    inside = (k + 1) * width <= behind
    worst = 0.0
    for b in np.unique(k[inside]):
        v = rho[k == b]
        worst = max(worst, float(v.max() - v.min()))
    return worst


def lattice(points, h):
    """Integer lattice coordinates of points that sit on a lattice of
    spacing h (to round-off), and the largest distance from it over h."""
    ijk = np.round(points / h).astype(np.int64)
    return ijk, float(np.max(np.abs(points / h - ijk)))


def axis_angle(p):
    """The angle (degrees) of each point p (rows) from the nearest
    coordinate axis: 0 on an axis, 54.7 on the diagonal of 3D (45 on a
    plane's)."""
    r = np.linalg.norm(p, axis=1)
    return np.degrees(np.arccos(np.clip(np.max(np.abs(p), axis=1) / np.where(r > 0, r, 1), -1, 1)))


def mesh_checks(d, ref, n):
    """Node crossing on the brick (the thesis's Figs. 3.13-3.14): the nodes
    placed in the lattice by their t = 0 positions (ref), then on each
    symmetry plane the quadrilateral faces with one corner of non-positive
    turn (non-convex) and with two or more (crossed), and the cells with a
    non-positive corner volume; and along each axis, the node pairs out of
    order (node i + 1 nearer the origin than node i, the thesis's node
    crossing). Returns {plane or "cells": [(radius, angle from the nearest
    axis, corners), ...], "axes": [(axis, i, its node's coordinate, node i +
    1's), ...]}."""
    h = 1.2 / n
    ijk, off = lattice(np.stack([ref["node_x"], ref["node_y"], ref["node_z"]], axis=1), h)
    if off > 1e-6 or len(ijk) != (n + 1) ** 3:
        raise ValueError(f"the nodes are not the {n + 1}^3 lattice (off by {off:.1e} h)")
    pos = np.empty((n + 1, n + 1, n + 1, 3))
    pos[ijk[:, 0], ijk[:, 1], ijk[:, 2]] = np.stack([d["node_x"], d["node_y"], d["node_z"]],
                                                     axis=1)
    out = {}
    for axis, name in ((2, "z = 0"), (1, "y = 0"), (0, "x = 0")):
        # The plane's nodes, by their lattice place along its two axes (u, v)
        # in order, so a face of the undeformed lattice, its corners taken
        # counterclockwise in (u, v), turns positively at each.
        u, v = [a for a in range(3) if a != axis]
        plane = np.take(pos, 0, axis=axis)[..., [u, v]]  # [i_u, i_v, 2]
        corners = [plane[:-1, :-1], plane[1:, :-1], plane[1:, 1:], plane[:-1, 1:]]
        turns = []
        for k in range(4):
            a, prev, nxt = corners[k], corners[k - 1], corners[(k + 1) % 4]
            e1, e2 = nxt - a, prev - a
            turns.append(e1[..., 0] * e2[..., 1] - e1[..., 1] * e2[..., 0])
        bad = np.sum(np.stack(turns) <= 0.0, axis=0)
        centre = sum(corners) / 4
        hits = []
        for iu, iv in zip(*np.nonzero(bad)):
            p = centre[iu, iv]
            hits.append((float(np.hypot(*p)),
                         float(np.degrees(np.arctan2(min(abs(p[0]), abs(p[1])),
                                                     max(abs(p[0]), abs(p[1]))))),
                         int(bad[iu, iv])))
        out[name] = hits
    # Corner volumes: at corner (a, b, c) of a cell, the three edges to its
    # neighbours along x, y and z, their triple product signed by
    # (-1)^(a + b + c) so that the undeformed cube's is h^3 at every corner.
    vols = []
    for a, b, c in itertools.product((0, 1), repeat=3):
        def node(da, db, dc):
            return pos[da:n + da, db:n + db, dc:n + dc]
        p0 = node(a, b, c)
        e = [node(1 - a, b, c) - p0, node(a, 1 - b, c) - p0, node(a, b, 1 - c) - p0]
        sign = -1.0 if (a + b + c) % 2 else 1.0
        vols.append(sign * np.einsum("...i,...i", e[0], np.cross(e[1], e[2])))
    bad = np.sum(np.stack(vols) <= 0.0, axis=0)
    idx = np.nonzero(bad)
    centre = (pos[:-1, :-1, :-1] + pos[1:, 1:, 1:]) / 2
    pts = centre[idx]
    out["cells"] = [(float(np.linalg.norm(p)), float(a), int(k))
                    for p, a, k in zip(pts, axis_angle(pts), bad[idx])]
    out["axes"] = []
    for axis, name in ((0, "x"), (1, "y"), (2, "z")):
        line = np.moveaxis(pos, axis, 0)[:, 0, 0, axis]
        out["axes"] += [(name, int(i), float(line[i]), float(line[i + 1]))
                        for i in np.nonzero(np.diff(line) <= 0.0)[0]]
    return out


def rows(ref, n):
    """The cell rows along the three axes and the diagonal, by centroid at t =
    0: {name: cell indices ordered outward}."""
    h = 1.2 / n
    ijk, off = lattice(centroids(ref) / h - 0.5, 1.0)
    if off > 1e-6:
        raise ValueError(f"the cell centroids are not the lattice (off by {off:.1e} h)")
    out = {}
    for axis, name in ((0, "x axis"), (1, "y axis"), (2, "z axis")):
        others = [a for a in range(3) if a != axis]
        sel = np.nonzero((ijk[:, others[0]] == 0) & (ijk[:, others[1]] == 0))[0]
        out[name] = sel[np.argsort(ijk[sel, axis])]
    sel = np.nonzero((ijk[:, 0] == ijk[:, 1]) & (ijk[:, 1] == ijk[:, 2]))[0]
    out["diagonal"] = sel[np.argsort(ijk[sel, 0])]
    return out


def measure(d, ref, n, euler, exact):
    """Every metric of one run (the module's docstring)."""
    c = centroids(d)
    r = np.linalg.norm(c, axis=1)
    rho = d["density"]
    densest = int(np.argmax(rho))
    out = {"t": d["t"], "steps": d["steps"],
           "l1": float(np.sum(np.abs(rho - exact(r)) * d["volume"])),
           "shock": float(r[densest]), "peak": float(rho[densest])}
    out["spread"] = radial_bin_spread(r, rho, 1.2 / n, out["shock"])
    images = permutation_images(centroids(ref), MATCH_TOL * 1.2)
    out["perm"], out["perm_missing"] = permutation_error(rho, images)
    out["rows"] = {}
    for name, cells in rows(ref, n).items():
        k = cells[np.argmax(rho[cells])]
        out["rows"][name] = (float(rho[k]), float(r[k]))
    if not euler:
        out["mesh"] = mesh_checks(d, ref, n)
    return out


def log_numbers(log):
    """Wall time, steps redone, entropy-limited cell-stages and (Euler) the
    remaps and FCR counters, from a run's log."""
    out = {}
    m = ELAPSED.search(log)
    out["time"] = float(m.group(1)) if m else None
    out["redone"] = int(m.group(1)) if (m := REDONE.search(log)) else 0
    out["limited"] = int(m.group(1)) if (m := LIMITED.search(log)) else 0
    if m := FCR.search(log):
        out["fcr"] = tuple(int(g) for g in m.groups())
    return out


def run_case(hydro_run, n, order, euler, work, reuse, exact):
    """One run, measured with its t = 0 reference (already run, run_all);
    {"error": ...} if either failed."""
    name = run_name(n, order, euler)
    try:
        _, ref_dump = run_deck(hydro_run, make_deck(n, 1, False, REF_T),
                               f"sedov_cube_{n}_ref", work, True)
        log, dump = run_deck(hydro_run, make_deck(n, order, euler), name, work, reuse)
    except RuntimeError as e:
        return {"error": str(e)}
    result = measure(load(dump), load(ref_dump), n, euler, exact)
    result.update(log_numbers(log))
    return result


def cost(n, order, euler):
    return n ** 4 * order * (2 if euler else 1)


def run_all(hydro_run, cases, work, jobs, reuse):
    exact = sedov_exact()
    # The t = 0 runs first, one per size, so parallel cases don't write the
    # same reference at once.
    for n in sorted({c[0] for c in cases}):
        run_deck(hydro_run, make_deck(n, 1, False, REF_T), f"sedov_cube_{n}_ref", work, reuse)
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(run_case, hydro_run, *c, work, reuse, exact): c
                   for c in sorted(cases, key=lambda c: -cost(*c))}
        return {futures[f]: f.result() for f in concurrent.futures.as_completed(futures)}


def summarize(hits):
    """Count, angle range (from the nearest axis) and radius range of mesh
    hits; 'none' if none."""
    if not hits:
        return "none"
    a = [h[1] for h in hits]
    r = [h[0] for h in hits]
    return (f"{len(hits)} (angle {min(a):.1f}-{max(a):.1f} deg, r {min(r):.3f}-{max(r):.3f})")


def report(results):
    ok, lines = True, []
    lines.append("| Run | Steps | Wall | Shock | Peak | L1 | Rate | Radial-bin spread | "
                 "Permutation error | Redone | Entropy-limited |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    cases = sorted(results, key=lambda c: (c[2], c[1], c[0]))
    for case in cases:
        res = results[case]
        n, order, eul = case
        label = f"{n}^3, order {order}" + (", Euler" if eul else "")
        if "error" in res:
            ok = False
            lines.append(f"| {label} | FAILED: {res['error'].splitlines()[-1][:80]} |")
            continue
        coarser = results.get((n // 2, order, eul))
        rate = ("" if coarser is None or "error" in coarser
                else f"{math.log2(coarser['l1'] / res['l1']):.2f}")
        wall = "-" if res["time"] is None else f"{res['time']:.0f} s"
        missing = f" ({res['perm_missing']} without an image)" if res["perm_missing"] else ""
        lines.append(f"| {label} | {res['steps']} | {wall} | {res['shock']:.4f} | "
                     f"{res['peak']:.3f} | {res['l1']:.4e} | {rate} | {res['spread']:.3f} | "
                     f"{res['perm']:.2e}{missing} | {res['redone']} | {res['limited']} |")
    for case in cases:
        res = results[case]
        if "error" in res:
            continue
        n, order, eul = case
        label = f"{n}^3 order {order}" + (" Euler" if eul else "")
        if abs(res["t"] - 1.0) > 1e-12:
            ok = False
            lines.append(f"{label}: ended at t = {res['t']}, not 1")
        rw = res["rows"]
        axes = [rw[a] for a in ("x axis", "y axis", "z axis")]
        texts = [f"{p:.3f} at r {r:.4f}" for p, r in axes]
        lines.append(f"{label}: axis rows' peak density "
                     + (f"{texts[0]} (each axis alike)" if len(set(texts)) == 1
                        else ", ".join(texts))
                     + f"; the diagonal's {rw['diagonal'][0]:.3f} at r {rw['diagonal'][1]:.4f}")
        if "mesh" in res:
            m = res["mesh"]
            faces = {plane: (f"non-convex faces {summarize([h for h in m[plane] if h[2] == 1])}; "
                             f"crossed {summarize([h for h in m[plane] if h[2] >= 2])}")
                     for plane in ("z = 0", "y = 0", "x = 0")}
            if len(set(faces.values())) == 1:  # the permutations' images of each other
                lines.append(f"  each symmetry plane (alike): {faces['z = 0']}")
            else:
                lines += [f"  plane {plane}: {text}" for plane, text in faces.items()]
            lines.append(f"  cells with a non-positive corner volume: {summarize(m['cells'])}"
                         f" (angle from the nearest axis in 3D, the diagonal at 54.7)")
            crossings = {a: "; ".join(f"node {i} at {xi:.4f}, node {i + 1} at {xj:.4f}"
                                      for b, i, xi, xj in m["axes"] if b == a)
                         for a in "xyz"}
            if len(set(crossings.values())) == 1:
                text = (crossings["x"] + " (each axis alike)") if crossings["x"] else "none"
            else:
                text = "; ".join(f"{a}: {c or 'none'}" for a, c in crossings.items())
            lines.append(f"  nodes out of order along an axis: {text}")
        if "fcr" in res:
            remaps, faces, energy, zeroed = res["fcr"]
            lines.append(f"  {remaps} remaps; FCR: {faces} faces limited, {energy} cells' mass "
                         f"and momentum limited by the corrected energy, {zeroed} zeroed")
    lag, eul = results.get((EULER_SIZE, 2, False)), results.get((EULER_SIZE, 2, True))
    if lag and eul and "error" not in lag and "error" not in eul:
        ratio = eul["perm"] / lag["perm"] if lag["perm"] > 0 else math.inf
        verdict = ("more than 10x: opens a task (roadmap.md, v0.5 gate item 6)"
                   if ratio > EULER_FACTOR else f"within {EULER_FACTOR:.0f}x")
        lines.append(f"Euler's permutation error at {EULER_SIZE}^3 over the Lagrangian run's "
                     f"(order 2): {eul['perm']:.2e} / {lag['perm']:.2e} = {ratio:.2f}, {verdict}")
    return ok, lines


def plot(results, work, path):
    """The radial density of each Lagrangian run against the exact one, and
    its mesh on the plane z = 0 (thesis Figs. 3.13-3.14)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cases = sorted(c for c in results if not c[2] and "error" not in results[c])
    exact = sedov_exact()
    fig, axes = plt.subplots(len(cases), 2, figsize=(10, 4.6 * len(cases)), squeeze=False)
    rs = np.linspace(0.0, 1.5, 3001)
    for (n, order, _), (ax, mx) in zip(cases, axes):
        d = load(work / f"{run_name(n, order, False)}_dump.json")
        ref = load(work / f"sedov_cube_{n}_ref_dump.json")
        r = np.linalg.norm(centroids(d), axis=1)
        ax.plot(rs, exact(rs), "r-", lw=1, label="exact (ExactPack)")
        ax.plot(r, d["density"], "g+", ms=3, alpha=0.4, label=f"order {order}")
        ax.set(xlim=(0, 1.5), ylim=(0, 7), xlabel="radius", ylabel="density",
               title=f"Sedov on the cube, {n}^3, order {order}, t = 1")
        ax.legend(loc="upper left")
        h = 1.2 / n
        ijk, _ = lattice(np.stack([ref["node_x"], ref["node_y"], ref["node_z"]], axis=1), h)
        on = ijk[:, 2] == 0
        grid = np.full((n + 1, n + 1, 2), np.nan)
        grid[ijk[on, 0], ijk[on, 1]] = np.stack([d["node_x"][on], d["node_y"][on]], axis=1)
        for i in range(n + 1):
            mx.plot(grid[i, :, 0], grid[i, :, 1], "b-", lw=0.5)
            mx.plot(grid[:, i, 0], grid[:, i, 1], "b-", lw=0.5)
        mx.set(xlim=(0, 1.2), ylim=(0, 1.2), aspect="equal", xlabel="x", ylabel="y",
               title="mesh on the plane z = 0")
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sizes", type=int, nargs="+", choices=sorted({c[0] for c in CASES}),
                        default=SIZES,
                        help="cells per side (default 20 40; 80, at order 2 only, runs ~6.5 h)")
    parser.add_argument("--orders", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument("--euler", action=argparse.BooleanOptionalAction, default=True,
                        help=f"the Euler run at {EULER_SIZE}^3, order 2 (when 40 is a size)")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--threads", type=int, default=None,
                        help="OMP_NUM_THREADS of each run (default: the environment's, else 1)")
    parser.add_argument("--work", type=pathlib.Path, default=None,
                        help="keep the decks, dumps and logs here instead of a temporary "
                             "directory")
    parser.add_argument("--reuse", action="store_true",
                        help="with --work: read the dump of a run whose deck is unchanged "
                             "there instead of running it again")
    parser.add_argument("--plot", type=pathlib.Path, default=None)
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    args = parser.parse_args()
    if args.reuse and args.work is None:
        parser.error("--reuse needs --work")
    if args.threads is not None:
        os.environ["OMP_NUM_THREADS"] = str(args.threads)
    os.environ.setdefault("OMP_NUM_THREADS", "1")  # the jobs fill the cores

    cases = [c for c in CASES
             if c[0] in args.sizes and c[1] in args.orders and (args.euler or not c[2])]
    with tempfile.TemporaryDirectory() as tmp:
        work = (args.work or pathlib.Path(tmp)).resolve()
        work.mkdir(parents=True, exist_ok=True)
        results = run_all(args.hydro_run.resolve(), cases, work, args.jobs, args.reuse)
        ok, lines = report(results)
        if args.plot:
            plot(results, work, args.plot)
    print("\n".join(lines))
    print("v0.5 gate item 6 (Sedov on the cube), reported: every run reached t = 1:",
          "yes" if ok else "NO")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
