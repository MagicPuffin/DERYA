#!/usr/bin/env python3
"""The v0.5 gate's item 2 (roadmap.md, "v0.5 gate"): Kidder's isentropic
compression of a spherical shell on the eighth shell (thesis Sec. 3.6).

Runs decks/spherical/kidder_shell_<n>.json (r in [0.9, 1], n x 2n x 2n cells
in each of three sectors, gamma = 5/3, rho 1 to 2, P = rho^gamma, Kidder's
pressure law on both spheres, walls on the planes) at both orders (order 2
with SP-V) to tau_1 = sqrt(3)/2 t_foc = 0.220270, where the exact shell is
the initial one scaled by h = 1/2 with rho = h^-3 rho0(r / h). r = |x_c|, the
radius of the cell's centroid (the mean of its nodes). Gated:
  - every run reaches tau_1;
  - L1 = sum_c |rho_c - rho(r_c)| V_c falls with resolution at each order,
    order 2's below order 1's at every resolution;
  - at the finest mesh: the inner and outer radii (the mean over the sphere's
    nodes) within 1% of 0.45 and 0.5 at both orders, order 2's entropy error
    max_c |P_c / rho_c^gamma - 1| <= 1e-2 over the cells whose centroid at t =
    0 is at least 10 degrees from the junction x = y = z (94% of the mass;
    Luca, 2027-01-02, Task 49c: the flow's own instability amplifies the
    mesh's error there), order 2's L1 rate above order 1's.
Reported: the entropy error over all cells, order 1's and its rate; the range of each sphere's radius
over its nodes and the node on the junction x = y = z; the scatter, the
largest (max - min) / mean density over one layer of cells; the junction's
cells (the 3 of each layer around it) against all: their largest relative
density and entropy errors; the cell of largest entropy error; the
permutation error (spherical_3d.py's).

Layers, spheres and junction are found at t = 0, on a one-step run of the
same deck (the dump's cell and node order depends only on the mesh).

With --tau2 the runs go to tau_2 = 0.99 t_foc instead (h = 0.141, where the
thesis's jet forms at the junction), reported, not gated. --sizes and
--orders select part of the runs; with --work DIR --reuse, a run whose deck
and dump are already in DIR is read, not run again. Runs are independent and
go in parallel (--jobs), costliest first, each with OMP_NUM_THREADS=--threads
(default: the environment's, else 1). At 40, ~1 h at order 1 and ~4 h at
order 2 at 4 threads. Exit status 0 iff the gate passes (a partial selection
is judged on what it ran). Run on demand, not from ctest.

Usage:
  python3 scripts/kidder_shell.py [--sizes 10 20 40] [--orders 1 2] [--tau2]
      [--jobs 1] [--threads 4] [--work DIR [--reuse]] [--plot PNG]
      [--hydro-run build/src/app/hydro_run]
"""
import argparse
import concurrent.futures
import json
import math
import os
import pathlib
import sys
import tempfile

import numpy as np

import spherical_3d as sph

REPO = pathlib.Path(__file__).parent.parent
DECKS = REPO / "decks" / "spherical"
GAMMA, R_IN, R_OUT, RHO_IN, RHO_OUT = 5.0 / 3.0, 0.9, 1.0, 1.0, 2.0
G1 = GAMMA - 1.0
T_FOCUS = math.sqrt(0.5 * G1 * (R_OUT ** 2 - R_IN ** 2)
                    / (GAMMA * RHO_OUT ** G1 - GAMMA * RHO_IN ** G1))  # thesis Eq. 3.12
TAU2 = 0.99 * T_FOCUS
RADIUS_TOL, ENTROPY_TOL = 0.01, 1e-2
JUNCTION_ANGLE = math.radians(10.0)  # the entropy gate's cells are at least this far off it


def h_of(t):
    return math.sqrt(1.0 - (t / T_FOCUS) ** 2)


def exact(r, t):
    """h^-3 rho0(r / h), rho0^(gamma-1) linear in r^2 (Eq. 3.10)."""
    h = h_of(t)
    w = ((r / h) ** 2 - R_IN ** 2) / (R_OUT ** 2 - R_IN ** 2)
    return ((1.0 - w) * RHO_IN ** G1 + w * RHO_OUT ** G1) ** (1.0 / G1) / h ** 3


def make_deck(n, order, t_end=None):
    deck = json.loads((DECKS / f"kidder_shell_{n}.json").read_text())
    deck["scheme"] = {"order": order}
    if order == 2:
        deck["scheme"]["limiter"] = "sp-v"
    if t_end is not None:
        deck["time"]["t_end"] = t_end
    deck["output"] = {"log_every": 100}
    return deck


def nodes_of(d):
    return np.stack([d["node_x"], d["node_y"], d["node_z"]], axis=1)


def places(ref, n):
    """From the t = 0 state: each cell's layer (0 inner), the junction's cells,
    and the nodes of the inner and outer sphere, with the junction's node on
    each."""
    c, x = sph.centroids(ref), nodes_of(ref)
    dr = (R_OUT - R_IN) / n
    # A centroid is the mean of nodes on two spheres, so inside its layer: by
    # up to 15% of dr below the middle at n = 10 (the sector cells' chords).
    layer = np.floor((np.linalg.norm(c, axis=1) - R_IN) / dr).astype(int)
    if len(c) != 12 * n ** 3 or np.any(np.bincount(layer, minlength=n) != 12 * n * n):
        raise ValueError(f"the cells are not {n} layers of {12 * n * n}")
    r = np.linalg.norm(x, axis=1)
    spheres = [np.nonzero(np.abs(r - b) < 1e-3 * dr)[0] for b in (R_IN, R_OUT)]
    per_sphere = 12 * n * n + 6 * n + 1  # three (2n + 1)^2 grids glued
    if any(len(s) != per_sphere for s in spheres):
        raise ValueError(f"{[len(s) for s in spheres]} nodes on the spheres, not {per_sphere}")

    def off_diagonal(p):  # the angle from x = y = z
        return np.arccos(np.clip(p.sum(axis=1) / (math.sqrt(3.0) * np.linalg.norm(p, axis=1)),
                                 -1.0, 1.0))
    angle = off_diagonal(c)
    junction = np.concatenate([(cells := np.nonzero(layer == k)[0])[np.argsort(angle[cells])[:3]]
                               for k in range(n)])
    tips = [s[np.argmin(off_diagonal(x[s]))] for s in spheres]
    return layer, junction, spheres, tips, angle


def measure(d, ref, n):
    layer, junction, spheres, tips, angle = places(ref, n)
    t, rho = d["t"], d["density"]
    r = np.linalg.norm(sph.centroids(d), axis=1)
    want = exact(r, t)
    error = np.abs(rho - want)
    entropy = np.abs(d["pressure"] / rho ** GAMMA - 1.0)
    node_r = np.linalg.norm(nodes_of(d), axis=1)
    worst = int(np.argmax(entropy))
    out = {"t": t, "steps": d["steps"], "l1": float(np.sum(error * d["volume"])),
           "radii": [float(node_r[s].mean()) for s in spheres],
           "ranges": [(float(node_r[s].min()), float(node_r[s].max())) for s in spheres],
           "tips": [float(node_r[p]) for p in tips],
           "entropy": float(entropy[worst]),
           "entropy_far": float(np.max(entropy[angle >= JUNCTION_ANGLE])),
           "entropy_at": (int(layer[worst]), float(np.degrees(angle[worst]))),
           "entropy_mean": float(np.average(entropy, weights=d["mass"])),
           "scatter": max(float(np.ptp(rho[layer == k]) / rho[layer == k].mean())
                          for k in range(n)),
           "max_error": float(np.max(error / want)),
           "junction_error": float(np.max(error[junction] / want[junction])),
           "junction_entropy": float(np.max(entropy[junction]))}
    images = sph.permutation_images(sph.centroids(ref), sph.MATCH_TOL)
    out["perm"], out["perm_missing"] = sph.permutation_error(rho, images)
    return out


def run_name(n, order, tau2):
    return f"kidder_shell_{n}_o{order}" + ("_tau2" if tau2 else "")


def run_case(hydro_run, n, order, tau2, work, reuse):
    try:
        _, ref = sph.run_deck(hydro_run, make_deck(n, 1, sph.REF_T), f"kidder_shell_{n}_ref",
                              work, True)
        log, dump = sph.run_deck(hydro_run, make_deck(n, order, TAU2 if tau2 else None),
                                 run_name(n, order, tau2), work, reuse)
    except RuntimeError as e:
        return {"error": str(e)}
    result = measure(sph.load(dump), sph.load(ref), n)
    result.update(sph.log_numbers(log))
    return result


def run_all(hydro_run, sizes, orders, tau2, work, jobs, reuse):
    for n in sizes:  # first, so parallel cases don't write the same reference
        sph.run_deck(hydro_run, make_deck(n, 1, sph.REF_T), f"kidder_shell_{n}_ref", work, reuse)
    cases = sorted(((n, o) for n in sizes for o in orders), key=lambda c: -c[0] ** 4 * c[1])
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {c: pool.submit(run_case, hydro_run, *c, tau2, work, reuse) for c in cases}
        return {c: f.result() for c, f in futures.items()}


def rate(results, n, order, key):
    a, b = results.get((n // 2, order)), results.get((n, order))
    if not a or not b or "error" in a or "error" in b:
        return None
    return math.log2(a[key] / b[key])


def report(results, sizes, orders):
    lines = ["| n, order | L1 | Rate | Inner (range; junction) | Outer (range; junction) | "
             "Entropy, max (layer, angle from x = y = z) | Rate | Entropy, max from 10 deg | "
             "Entropy, mass mean | Scatter | "
             "Max error, all / junction | Junction entropy | Permutation error | Steps | "
             "Redone | Entropy-limited | Wall |", "|" + "---|" * 17]
    for order in orders:
        for n in sizes:
            res = results[(n, order)]
            if "error" in res:
                lines.append(f"| {n}, {order} | FAILED: {res['error'].splitlines()[-1][:120]} |")
                continue
            rates = [rate(results, n, order, k) for k in ("l1", "entropy")]
            rates = ["" if x is None else f"{x:.2f}" for x in rates]
            radii = [f"{m:.5f} ({lo:.5f}-{hi:.5f}; {tip:.5f})" for m, (lo, hi), tip in
                     zip(res["radii"], res["ranges"], res["tips"])]
            k, a = res["entropy_at"]
            missing = f" ({res['perm_missing']} without an image)" if res["perm_missing"] else ""
            wall = "-" if res["time"] is None else f"{res['time']:.0f} s"
            lines.append(
                f"| {n}, {order} | {res['l1']:.3e} | {rates[0]} | {radii[0]} | {radii[1]} | "
                f"{res['entropy']:.4f} ({k}, {a:.1f} deg) | {rates[1]} | "
                f"{res['entropy_far']:.4f} | {res['entropy_mean']:.2e} | {res['scatter']:.2e} | {res['max_error']:.2e} / "
                f"{res['junction_error']:.2e} | {res['junction_entropy']:.2e} | "
                f"{res['perm']:.1e}{missing} | {res['steps']} | {res['redone']} | "
                f"{res['limited']} | {wall} |")
    return lines


def gate(results, sizes, orders):
    """[(passed, text), ...] of the gate's conditions on the runs there are."""
    t_end = {n: make_deck(n, 1)["time"]["t_end"] for n in sizes}
    checks = [(all("error" not in results[(n, o)] and results[(n, o)]["t"] == t_end[n]
                   for n in sizes for o in orders), "every run reaches tau_1")]
    if not checks[0][0]:
        return checks
    l1 = {c: r["l1"] for c, r in results.items()}
    for o in orders:
        checks.append((all(l1[(b, o)] < l1[(a, o)] for a, b in zip(sizes, sizes[1:])),
                       f"order {o}: L1 falls with resolution"))
    if len(orders) == 2:
        checks.append((all(l1[(n, 2)] < l1[(n, 1)] for n in sizes),
                       "L1 at order 2 below order 1 at every resolution"))
    n = sizes[-1]
    for o in orders:
        off = [abs(r / (0.5 * b) - 1.0) for r, b in zip(results[(n, o)]["radii"], (R_IN, R_OUT))]
        checks.append((max(off) <= RADIUS_TOL, f"order {o} at {n}: radii off by {off[0]:.2%} "
                       f"and {off[1]:.2%} (<= 1%)"))
    if 2 in orders:
        e, e_all = results[(n, 2)]["entropy_far"], results[(n, 2)]["entropy"]
        checks.append((e <= ENTROPY_TOL, f"order 2 at {n}: entropy error {e:.4f} (<= 0.01) from "
                       f"10 deg off the junction; over all cells {e_all:.4f}, reported"))
    r1, r2 = rate(results, n, 1, "l1"), rate(results, n, 2, "l1")
    if r1 is not None and r2 is not None:
        checks.append((r2 > r1, f"L1 rate to {n}: order 2 {r2:.2f} above order 1 {r1:.2f}"))
    return checks


def plot(results, sizes, orders, tau2, work, path):
    """Every cell's density against its centroid's radius over the exact
    profile (thesis Figs. 3.17c, 3.19c), a panel per resolution."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, muted, grid = "#0b0b0b", "#898781", "#e1e0d9"
    colors = {1: "#2a78d6", 2: "#eb6834"}  # plot_kidder.py's
    fig, axes = plt.subplots(1, len(sizes), figsize=(4.6 * len(sizes), 4.2), squeeze=False,
                             sharey=True)
    for n, ax in zip(sizes, axes[0]):
        for o in orders:
            if "error" in results[(n, o)]:
                continue
            d = sph.load(work / f"{run_name(n, o, tau2)}_dump.json")
            ax.plot(np.linalg.norm(sph.centroids(d), axis=1), d["density"], ".", ms=3,
                    color=colors[o], label=f"order {o}" + (", SP-V" if o == 2 else ""),
                    rasterized=True)
        t = TAU2 if tau2 else make_deck(n, 1)["time"]["t_end"]
        r = np.linspace(R_IN, R_OUT, 200) * h_of(t)
        ax.plot(r, exact(r, t), color=ink, lw=1.2, label="exact")
        ax.set_title(f"{n} x {4 * n}, t = {t:.6f}", color=ink, fontsize=11, loc="left")
        ax.set_xlabel("r", color=muted)
        ax.grid(True, color=grid, linewidth=0.8)
        ax.tick_params(colors=muted)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0][0].set_ylabel("density", color=muted)
    axes[0][0].legend(frameon=False, labelcolor=ink)
    fig.suptitle("Kidder's shell on the eighth shell", color=ink)
    fig.tight_layout()
    fig.savefig(path, dpi=120)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sizes", type=int, nargs="+", choices=[10, 20, 40],
                        default=[10, 20, 40], help="cells along a radius")
    parser.add_argument("--orders", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument("--tau2", action="store_true", help="run to tau_2 (reported, not gated)")
    parser.add_argument("--jobs", type=int, default=1)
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
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    sizes, orders = sorted(set(args.sizes)), sorted(set(args.orders))

    with tempfile.TemporaryDirectory() as tmp:
        work = (args.work or pathlib.Path(tmp)).resolve()
        work.mkdir(parents=True, exist_ok=True)
        results = run_all(args.hydro_run.resolve(), sizes, orders, args.tau2, work, args.jobs,
                          args.reuse)
        print("\n".join(report(results, sizes, orders)))
        if args.plot:
            plot(results, sizes, orders, args.tau2, work, args.plot)
    if args.tau2:
        print("tau_2 is reported, not gated")
        sys.exit(0)
    checks = gate(results, sizes, orders)
    for ok, text in checks:
        print(f"  {'ok  ' if ok else 'FAIL'} {text}")
    whole = sizes == [10, 20, 40] and orders == [1, 2]
    print(f"v0.5 gate item 2 (Kidder on the eighth shell){'' if whole else ', partial'}:",
          "PASS" if all(ok for ok, _ in checks) else "FAIL")
    sys.exit(0 if all(ok for ok, _ in checks) else 1)


if __name__ == "__main__":
    main()
