#!/usr/bin/env python3
"""Convergence of Sod, Noh, Saltzman, LeBlanc, Sedov and Kidder: L1 density errors and rates.

Runs hydro_run on each deck family decks/convergence/<problem>_<n>.json
(n cells along the flow) at each scheme order, and prints the L1 density
error against the exact solution, sum_c |rho_c - rho(x_c)| V_c / A (A the
fixed y-z cross-section, so V_c / A is the cell's length; rho at the cell's
centroid), with the observed rate between successive resolutions; for the
radial problems (cylindrical Sedov, decks n x n x 1 on the quarter plane;
Kidder's shell, n x 4n x 1 in r x theta) sum_c |rho_c - rho(r_c)| V_c /
L_z, per unit length of slab. Checks
the v0.2 gate (roadmap.md): the second-order error below the first-order
one at every resolution, and the v0.3 gate's LeBlanc shock-position bound
on leblanc_layer (the heavy gas at the contact refined, Task 19c); the
uniform leblanc family's shock is reported, not gated, and Sedov's shock
radius (the densest cell's) within 0.05 of 1, the symmetry spread
reported, and Kidder's: the shell's inner and outer radii within 1% of
0.45 and 0.5, max |P / rho^gamma - 1| <= 1e-2 at order 2 (order 1's
reported), the order-2 rate above the order-1 rate (between the two
finest meshes). Optionally plots error against resolution. Runs are independent
and go in parallel (--jobs). Run on demand, not from ctest; the ctest covers
the cheaper families.

The exact solutions are evaluated here, not interpolated from
tests/oracle_data/ (sampled every 0.005, too coarse at 200 cells, and the
Sod file marks no jumps): Sod and LeBlanc by an exact Riemann solver, planar
Noh and the Saltzman piston in closed form. Sedov is the exception:
ExactPack's profile in tests/oracle_data/sedov.json, every 0.001 with the
shock as a jump. Kidder is a closed form, with no oracle file. The others agree with the oracle files
at their sample points (--check-oracles); for LeBlanc that compares this
solver with ExactPack's, an independent evaluation.

Usage:
  python3 scripts/convergence.py [--problems sod noh saltzman leblanc leblanc_layer sedov
                                              kidder]
      [--sizes N ...] [--orders 1 2] [--limiter sp-v] [--jobs 8] [--plot convergence.png]
      [--markdown] [--hydro-run build/src/app/hydro_run] [--keep-dumps DIR]
      [--check-oracles]
"""
import argparse
import bisect
import concurrent.futures
import json
import math
import pathlib
import subprocess
import sys
import tempfile
import time

REPO = pathlib.Path(__file__).parent.parent
DECKS = REPO / "decks" / "convergence"


def sod_exact(x, t=0.2, gamma=1.4, left=(1.0, 0.0, 1.0), right=(0.125, 0.0, 0.1),
              x0=0.5):
    """Density of the exact Riemann solution (rho, u, P states) at x."""
    rl, ul, pl = left
    rr, ur, pr = right
    al, ar = math.sqrt(gamma * pl / rl), math.sqrt(gamma * pr / rr)

    def f(p, r, pk, a):  # velocity change across a wave to pressure p
        if p > pk:  # shock
            A, B = 2.0 / ((gamma + 1.0) * r), (gamma - 1.0) / (gamma + 1.0) * pk
            return (p - pk) * math.sqrt(A / (p + B))
        return 2.0 * a / (gamma - 1.0) * ((p / pk) ** ((gamma - 1.0) / (2.0 * gamma)) - 1.0)

    lo, hi = 1e-12, 10.0 * max(pl, pr)  # bisection on f_l + f_r + du = 0
    for _ in range(200):
        p = 0.5 * (lo + hi)
        if f(p, rl, pl, al) + f(p, rr, pr, ar) + ur - ul > 0.0:
            hi = p
        else:
            lo = p
    p = 0.5 * (lo + hi)
    u = 0.5 * (ul + ur) + 0.5 * (f(p, rr, pr, ar) - f(p, rl, pl, al))
    s = (x - x0) / t
    g = (gamma - 1.0) / (gamma + 1.0)
    if s < u:  # left of the contact
        if p > pl:
            shock = ul - al * math.sqrt((gamma + 1.0) / (2 * gamma) * p / pl
                                        + (gamma - 1.0) / (2 * gamma))
            return rl if s < shock else rl * (p / pl + g) / (g * p / pl + 1.0)
        a_star = al * (p / pl) ** ((gamma - 1.0) / (2.0 * gamma))
        if s < ul - al:
            return rl
        if s > u - a_star:
            return rl * (p / pl) ** (1.0 / gamma)
        return rl * (2.0 / (gamma + 1.0) + g / al * (ul - s)) ** (2.0 / (gamma - 1.0))
    if p > pr:  # right of the contact
        shock = ur + ar * math.sqrt((gamma + 1.0) / (2 * gamma) * p / pr
                                    + (gamma - 1.0) / (2 * gamma))
        return rr if s > shock else rr * (p / pr + g) / (g * p / pr + 1.0)
    a_star = ar * (p / pr) ** ((gamma - 1.0) / (2.0 * gamma))
    if s > ur + ar:
        return rr
    if s < u + a_star:
        return rr * (p / pr) ** (1.0 / gamma)
    return rr * (2.0 / (gamma + 1.0) - g / ar * (ur - s)) ** (2.0 / (gamma - 1.0))


def noh_exact(x, t=0.6, gamma=5.0 / 3.0):
    """Planar Noh, rho0 = 1, u0 = -1 into a wall at x = 0: rho = (g+1)/(g-1)
    behind the shock at x = t (g - 1) / 2, 1 ahead."""
    return (gamma + 1.0) / (gamma - 1.0) if x < 0.5 * (gamma - 1.0) * t else 1.0


def saltzman_exact(x, t=0.6, gamma=5.0 / 3.0):
    """Saltzman piston at u = 1 from x = 0 into cold gas at rest: Noh in the
    piston frame, shock at x = t (g + 1) / 2."""
    return (gamma + 1.0) / (gamma - 1.0) if x < 0.5 * (gamma + 1.0) * t else 1.0


def leblanc_exact(x, t=6.0, gamma=5.0 / 3.0):
    """LeBlanc shock tube (decisions.md): (rho, eps) = (1, 0.1) | (1e-3, 1e-7)
    at x = 3, at rest; P = (gamma - 1) rho eps."""
    return sod_exact(x, t, gamma, left=(1.0, 0.0, (gamma - 1.0) * 0.1),
                     right=(1e-3, 0.0, (gamma - 1.0) * 1e-10), x0=3.0)


def oracle_profile(name, field="density"):
    """A radial profile from tests/oracle_data/<name>.json, linear between
    samples except across its "jumps", where a point takes the sample on its
    own side (as the ctest's exact_at). Beyond the last sample, the last."""
    oracle = json.loads((REPO / "tests" / "oracle_data" / f"{name}.json").read_text())
    xs, fs, jumps = oracle["x"], oracle[field], oracle.get("jumps", [])

    def profile(r):
        i = min(max(bisect.bisect_left(xs, r), 1), len(xs) - 1)
        for jump in jumps:
            if xs[i - 1] < jump <= xs[i]:
                return fs[i - 1] if r < jump else fs[i]
        w = min((r - xs[i - 1]) / (xs[i] - xs[i - 1]), 1.0)
        return (1.0 - w) * fs[i - 1] + w * fs[i]
    return profile


_SEDOV = []


def sedov_exact(r):
    """Cylindrical Sedov at t = 1 (decisions.md): the ExactPack profile of
    tests/oracle_data/sedov.json, sampled every 0.001 with the shock at
    r = 1.0000005 as a jump. Interpolated, not solved here: ExactPack's
    integrals are not worth repeating, and the samples are 10 per cell of
    the 120 mesh."""
    if not _SEDOV:
        _SEDOV.append(oracle_profile("sedov"))
    return _SEDOV[0](r)


# Kidder's shell (decisions.md, "v0.3 test problems"): gamma = 2 in 2D, r in
# [0.9, 1], rho 1 and 2 at the ends, P = rho^gamma, compressed to tau_1, h =
# 1/2.
KIDDER_GAMMA, KIDDER_R, KIDDER_RHO = 2.0, (0.9, 1.0), (1.0, 2.0)
KIDDER_T_FOCUS = math.sqrt((KIDDER_GAMMA - 1.0) / 2.0 * (KIDDER_R[1] ** 2 - KIDDER_R[0] ** 2)
                           / (KIDDER_GAMMA * (KIDDER_RHO[1] ** (KIDDER_GAMMA - 1.0)
                                              - KIDDER_RHO[0] ** (KIDDER_GAMMA - 1.0))))
KIDDER_TAU1 = math.sqrt(3.0) / 2.0 * KIDDER_T_FOCUS


def kidder_h(t):
    """Thesis Eq. 3.11: R = h(t) r."""
    return math.sqrt(1.0 - (t / KIDDER_T_FOCUS) ** 2)


def kidder_density0(r):
    """Thesis Eq. 3.10: rho^(gamma-1) linear in r^2 across the shell."""
    (r0, r1), (d0, d1), g1 = KIDDER_R, KIDDER_RHO, KIDDER_GAMMA - 1.0
    w = (r * r - r0 * r0) / (r1 * r1 - r0 * r0)
    return ((1.0 - w) * d0 ** g1 + w * d1 ** g1) ** (1.0 / g1)


def kidder_exact(r, t=KIDDER_TAU1):
    """Kidder's shell at time t: h^-2 rho0(r / h) (a 2D homothety; the
    formula extended outside the shell), as app::kidder_exact_density."""
    h = kidder_h(t)
    return kidder_density0(r / h) / (h * h)


EXACT = {"sod": sod_exact, "noh": noh_exact, "saltzman": saltzman_exact,
         "leblanc": leblanc_exact, "leblanc_layer": leblanc_exact, "sedov": sedov_exact,
         "kidder": kidder_exact}
RADIAL = {"sedov", "kidder"}
# The rest: --sizes. leblanc_layer's n is the base mesh (cells 9/n away from
# the layer [2.96, 3], which is refined x64).
SIZES = {"leblanc": [225, 450, 900], "leblanc_layer": [225, 450, 900],
         "sedov": [30, 60, 120], "kidder": [10, 20, 40]}
# Not compared with an oracle file by --check-oracles: leblanc_layer's is
# leblanc's, sedov's exact solution is its oracle file, kidder has none.
ORACLE = {"leblanc_layer": "leblanc", "sedov": "sedov", "kidder": None}

# v0.3 gate (roadmap.md): LeBlanc's shock position within 0.1 of 7.975 at
# the finest resolution, on the layered meshes (Task 19b/19c); reported for
# the uniform ones.
LEBLANC_SHOCK, LEBLANC_SHOCK_TOL = 7.974710, 0.1
GATED_SHOCK = {"leblanc_layer"}
# Sedov: the shock radius (of the densest cell) within 0.05 of 1 at the
# finest resolution; the symmetry spread reported, not gated.
SEDOV_SHOCK, SEDOV_SHOCK_TOL = 1.0, 0.05
# Kidder at the finest resolution: the inner and outer radii within 1% of
# h(tau_1) r = 0.45, 0.5; at order 2, the entropy P / rho^gamma within 1e-2
# of 1 (order 1's is O(h), reported: roadmap.md, reworded after Task 23).
KIDDER_RADIUS_TOL, KIDDER_ENTROPY_TOL = 0.01, 1e-2


def check_oracles():
    """Max |exact - oracle| density over each oracle file's samples, skipping
    samples within 0.006 of a discontinuity (where they are on either side)."""
    jumps = {"sod": [0.5 + 0.92745 * 0.2, 0.5 + 1.75216 * 0.2], "noh": [0.2],
             "saltzman": [0.8], "leblanc": [6.731032, 7.974710]}
    for name, exact in EXACT.items():
        if name in ORACLE:
            continue
        oracle = json.loads((REPO / "tests" / "oracle_data" / f"{name}.json").read_text())
        worst = max(abs(exact(x) - r) for x, r in zip(oracle["x"], oracle["density"])
                    if all(abs(x - j) > 0.006 for j in jumps[name]))
        print(f"{name}: max |exact - oracle| density {worst:.2e}")


def l1_density_error(dump, exact):
    cells = dump["cells"]
    nodes = dump["nodes"]
    area = ((max(nodes["y"]) - min(nodes["y"])) * (max(nodes["z"]) - min(nodes["z"])))
    return sum(abs(r - exact(x)) * v / area for x, v, r in
               zip(cells["centroid_x"], cells["volume"], cells["density"]))


def cell_radii(dump):
    cells = dump["cells"]
    return [math.hypot(x, y) for x, y in zip(cells["centroid_x"], cells["centroid_y"])]


def radial_l1_density_error(dump, exact):
    """sum_c |rho_c - rho(r_c)| V_c / L_z, r_c the radius of the centroid
    (node average) in x-y, L_z the slab's thickness (decisions.md, "Error
    metric")."""
    cells = dump["cells"]
    lz = max(dump["nodes"]["z"]) - min(dump["nodes"]["z"])
    return sum(abs(r - exact(rc)) * v / lz for rc, v, r in
               zip(cell_radii(dump), cells["volume"], cells["density"]))


def densest_radius(dump):
    """Radius of the densest cell (the v0.3 gate's Sedov shock radius)."""
    rho = dump["cells"]["density"]
    return cell_radii(dump)[max(range(len(rho)), key=rho.__getitem__)]


def symmetry_spread(dump, width, behind):
    """The largest spread (max - min) of cell density over the cells in one
    radial bin [k width, (k + 1) width), over the bins wholly inside
    r < behind (decisions.md, "Error metric")."""
    bins = {}
    for rc, r in zip(cell_radii(dump), dump["cells"]["density"]):
        bins.setdefault(int(rc // width), []).append(r)
    return max((max(v) - min(v) for k, v in bins.items() if (k + 1) * width <= behind),
               default=0.0)


def shell_radii(dump, n_r):
    """Mean radius of the nodes on the inner (i = 0) and outer (i = n_r)
    surfaces of a polar mesh with n_r cells in r (node i + (n_r + 1) j')."""
    nodes = dump["nodes"]
    radii = [math.hypot(x, y) for x, y in zip(nodes["x"], nodes["y"])]
    inner = radii[0::n_r + 1]
    outer = radii[n_r::n_r + 1]
    return sum(inner) / len(inner), sum(outer) / len(outer)


def entropy_error(dump, gamma):
    """max_c |P_c / rho_c^gamma - 1| (Kidder's gas starts at P = rho^gamma)."""
    cells = dump["cells"]
    return max(abs(p / r ** gamma - 1.0) for p, r in zip(cells["pressure"], cells["density"]))


def shock_position(dump, level=2.5e-3):
    """The last crossing of rho = level along x, interpolated linearly between
    the centroids of the last cell above it and the next (LeBlanc: halfway
    between the shocked 4e-3 and the 1e-3 ahead, by the v0.3 gate)."""
    cells = sorted(zip(dump["cells"]["centroid_x"], dump["cells"]["density"]))
    last = max(i for i, (_, r) in enumerate(cells) if r > level)
    if last + 1 == len(cells):
        return cells[last][0]
    (x0, r0), (x1, r1) = cells[last], cells[last + 1]
    return x0 + (r0 - level) / (r0 - r1) * (x1 - x0)


def run_one(hydro_run, problem, n, order, work, limiter="sp-v"):
    deck = json.loads((DECKS / f"{problem}_{n}.json").read_text())
    deck.setdefault("scheme", {})["order"] = order
    if order == 2:
        deck["scheme"]["limiter"] = limiter
    deck_path = work / f"{problem}_{n}_o{order}.json"
    dump_path = work / f"{problem}_{n}_o{order}_dump.json"
    deck_path.write_text(json.dumps(deck))
    start = time.time()
    proc = subprocess.run([str(hydro_run), str(deck_path), str(dump_path)],
                          capture_output=True, text=True)
    elapsed = time.time() - start
    if proc.returncode != 0:
        return {"error": proc.stderr.strip() or proc.stdout.strip(), "time": elapsed}
    dump = json.loads(dump_path.read_text())
    l1 = radial_l1_density_error if problem in RADIAL else l1_density_error
    result = {"l1": l1(dump, EXACT[problem]), "steps": dump["steps"], "time": elapsed}
    if problem.startswith("leblanc"):
        result["shock"] = shock_position(dump)
    if problem == "sedov":
        result["shock"] = densest_radius(dump)
        result["spread"] = symmetry_spread(dump, 1.2 / n, result["shock"])
        result["peak"] = max(dump["cells"]["density"])
    if problem == "kidder":
        result["radii"] = shell_radii(dump, n)
        result["entropy"] = entropy_error(dump, KIDDER_GAMMA)
    return result


def plot(results, problems, sizes, orders, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator

    # Reference palette (dataviz skill), light mode: categorical slots 1-2,
    # recessive axes and grid, text in ink tokens.
    colors = {1: "#2a78d6", 2: "#eb6834"}
    markers = {1: "o", 2: "s"}
    ink, muted, grid, surface = "#0b0b0b", "#898781", "#e1e0d9", "#fcfcfb"
    fig, axes = plt.subplots(1, len(problems), figsize=(4.2 * len(problems), 3.6),
                             facecolor=surface, squeeze=False)
    for ax, problem in zip(axes[0], problems):
        ax.set_facecolor(surface)
        for order in orders:
            pts = [(n, results[(problem, n, order)]["l1"]) for n in sizes[problem]
                   if "l1" in results[(problem, n, order)]]
            if not pts:
                continue
            ax.plot(*zip(*pts), color=colors[order], marker=markers[order],
                    markersize=8, linewidth=2, label=f"order {order}")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(sizes[problem])
        ax.set_xticklabels([str(n) for n in sizes[problem]])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_title(problem.capitalize(), color=ink, fontsize=11, loc="left")
        ax.set_xlabel("cells along the flow", color=muted)
        ax.grid(True, color=grid, linewidth=0.8)
        ax.tick_params(colors=muted)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(muted)
    axes[0][0].set_ylabel("L1 density error", color=muted)
    axes[0][-1].legend(frameon=False, labelcolor=ink)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor=surface)
    print(f"wrote {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--problems", nargs="+", choices=list(EXACT),
                        default=list(EXACT))
    parser.add_argument("--sizes", type=int, nargs="+", default=None,
                        help="cells along the flow (default 50 100 200, LeBlanc 225 450 900, "
                             "Sedov 30 60 120, Kidder 10 20 40 in r)")
    parser.add_argument("--orders", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument("--limiter", choices=["sp-v", "mm", "none"], default="sp-v",
                        help="order 2's limiter (default sp-v, the gate's)")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("--plot", type=pathlib.Path, default=None,
                        help="write a PNG of error against resolution")
    parser.add_argument("--markdown", action="store_true",
                        help="print the table as Markdown (for vv_catalog.md)")
    parser.add_argument("--keep-dumps", type=pathlib.Path, default=None,
                        help="write the decks and dumps here (<problem>_<n>_o<order>_dump.json) "
                             "instead of a temporary directory, e.g. for plot_comparison.py")
    parser.add_argument("--check-oracles", action="store_true",
                        help="compare the exact solutions with tests/oracle_data and exit")
    args = parser.parse_args()
    if args.check_oracles:
        check_oracles()
        return

    sizes = {p: args.sizes or SIZES.get(p, [50, 100, 200]) for p in args.problems}
    keys = [(p, n, o) for p in args.problems for n in sizes[p] for o in args.orders]
    results = {}
    with tempfile.TemporaryDirectory() as tmp, \
            concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        # Largest runs first, so they don't finish last.
        order = sorted(keys, key=lambda k: -(k[1] ** 2 * k[2]))
        work = args.keep_dumps or pathlib.Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        futures = {pool.submit(run_one, args.hydro_run, *k, work, args.limiter): k
                   for k in order}
        for future in concurrent.futures.as_completed(futures):
            results[futures[future]] = future.result()

    gate_ok = True
    if args.markdown:
        print("| Problem | Cells | " + " | ".join(
            f"Order {o} L1 | rate" for o in args.orders) + " |")
        print("|---|---|" + "---|---|" * len(args.orders))
    for problem in args.problems:
        if not args.markdown:
            print(f"{problem}: L1 density error (rate), steps, time")
        for i, n in enumerate(sizes[problem]):
            cols = []
            for o in args.orders:
                r = results[(problem, n, o)]
                if "l1" not in r:
                    cols.append(("FAILED", "", r["error"].splitlines()[-1][:80]))
                    gate_ok = False
                    continue
                rate = ""
                prev = results[(problem, sizes[problem][i - 1], o)] if i else None
                if prev and "l1" in prev:
                    rate = f"{math.log(prev['l1'] / r['l1']) / math.log(n / sizes[problem][i - 1]):.2f}"
                extra = f", shock {r['shock']:.4f}" if "shock" in r else ""
                if "spread" in r:
                    extra += f", peak rho {r['peak']:.3f}, spread {r['spread']:.3f}"
                if "radii" in r:
                    extra += (f", radii {r['radii'][0]:.5f} {r['radii'][1]:.5f}, "
                              f"entropy {r['entropy']:.2e}")
                cols.append((f"{r['l1']:.3e}", rate,
                             f"{r['steps']} steps {r['time']:.1f} s{extra}"))
            if args.markdown:
                print(f"| {problem} | {n} | " + " | ".join(f"{c[0]} | {c[1]}" for c in cols) + " |")
            else:
                print(f"  {n:>4}  " + "   ".join(
                    f"order {o}: {c[0]} ({c[1] or '-'}), {c[2]}"
                    for o, c in zip(args.orders, cols)))
            if 1 in args.orders and 2 in args.orders:
                e1, e2 = (results[(problem, n, o)].get("l1") for o in (1, 2))
                if e1 is None or e2 is None or not e2 < e1:
                    gate_ok = False
                    print(f"  gate: {problem} at {n}: order 2 not below order 1")
        if problem.startswith("leblanc"):
            finest = sizes[problem][-1]
            for o in args.orders:
                shock = results[(problem, finest, o)].get("shock")
                if shock is None or abs(shock - LEBLANC_SHOCK) > LEBLANC_SHOCK_TOL:
                    gated = problem in GATED_SHOCK
                    gate_ok = gate_ok and not gated
                    print(f"  {'gate' if gated else 'reported, not gated'}: {problem} at "
                          f"{finest}, order {o}: shock at {shock}, not within "
                          f"{LEBLANC_SHOCK_TOL} of {LEBLANC_SHOCK}")
        if problem == "sedov":
            finest = sizes[problem][-1]
            for o in args.orders:
                shock = results[(problem, finest, o)].get("shock")
                if shock is None or abs(shock - SEDOV_SHOCK) > SEDOV_SHOCK_TOL:
                    gate_ok = False
                    print(f"  gate: sedov at {finest}, order {o}: shock at {shock}, not "
                          f"within {SEDOV_SHOCK_TOL} of {SEDOV_SHOCK}")
        if problem == "kidder":
            finest = sizes[problem][-1]
            h = kidder_h(KIDDER_TAU1)
            for o in args.orders:
                r = results[(problem, finest, o)]
                for name, got, want in zip(("inner", "outer"), r.get("radii", (None, None)),
                                           (h * KIDDER_R[0], h * KIDDER_R[1])):
                    if got is None or abs(got / want - 1.0) > KIDDER_RADIUS_TOL:
                        gate_ok = False
                        print(f"  gate: kidder at {finest}, order {o}: {name} radius {got}, "
                              f"not within {KIDDER_RADIUS_TOL:.0%} of {want}")
                entropy = r.get("entropy")
                if entropy is None or entropy > KIDDER_ENTROPY_TOL:
                    gated = o == 2
                    gate_ok = gate_ok and not gated
                    print(f"  {'gate' if gated else 'reported, not gated'}: kidder at {finest}, "
                          f"order {o}: max |P / rho^gamma - 1| = {entropy}, above "
                          f"{KIDDER_ENTROPY_TOL}")
            if 1 in args.orders and 2 in args.orders and len(sizes[problem]) > 1:
                coarse, fine = sizes[problem][-2:]
                rates = []
                for o in (1, 2):
                    e0 = results[(problem, coarse, o)].get("l1")
                    e1 = results[(problem, fine, o)].get("l1")
                    rates.append(math.log(e0 / e1) / math.log(fine / coarse)
                                 if e0 and e1 else None)
                if None in rates or not rates[1] > rates[0]:
                    gate_ok = False
                    print(f"  gate: kidder {coarse} -> {fine}: order-2 rate {rates[1]} not above "
                          f"the order-1 rate {rates[0]}")
    if 1 in args.orders and 2 in args.orders:
        print("gate (order 2 below order 1 everywhere, LeBlanc layer and Sedov shock bounds, "
              "Kidder radii, order-2 entropy and rates):",
              "PASS" if gate_ok else "FAIL")
    if args.plot:
        plot(results, args.problems, sizes, args.orders, args.plot)
    sys.exit(0 if gate_ok else 1)


if __name__ == "__main__":
    main()
