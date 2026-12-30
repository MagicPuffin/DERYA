#!/usr/bin/env python3
"""Convergence of Sod, Noh, Saltzman, LeBlanc, Sedov, Kidder and Guderley: L1 density errors and rates.

Runs hydro_run on each deck family decks/convergence/<problem>_<n>.json
(n cells along the flow) at each scheme order, and prints the L1 density
error against the exact solution, sum_c |rho_c - rho(x_c)| V_c / A (A the
fixed y-z cross-section, so V_c / A is the cell's length; rho at the cell's
centroid), with the observed rate between successive resolutions; for the
radial problems (cylindrical Sedov, decks n x n x 1 on the quarter plane;
Kidder's shell, n x 4n x 1 in r x theta; Guderley, 3n/2 x 2n/5 x 1 on r
in [0, 3], so n cells on [0, 2], the sum over r_c <= 1 only) sum_c |rho_c - rho(r_c)| V_c / L_z,
per unit length of slab. Checks
the v0.2 gate (roadmap.md): the second-order error below the first-order
one at every resolution, and the v0.3 gate's LeBlanc shock-position bound
on leblanc_layer (the heavy gas at the contact refined, Task 19c); the
uniform leblanc family's shock is reported, not gated, and Sedov's shock
radius (the densest cell's) within 0.05 of 1, the symmetry spread
reported, and Kidder's: the shell's inner and outer radii within 1% of
0.45 and 0.5, max |P / rho^gamma - 1| <= 1e-2 at order 2 (order 1's
reported), the order-2 rate above the order-1 rate (between the two
finest meshes); and Guderley's converging-shock radius at t = 0.6 within
0.02 of 0.2607 at 100, with order 2 below order 1 at t = 0.6 and at t = 0.9
(the shock trajectory over t = 0.1, ..., 0.7 reported, not gated; the 200
mesh runs to t = 0.6 only). Every family's error must fall with resolution
at both orders (the v0.3 gate's item 2). Optionally plots error against
resolution. Runs are independent and go in parallel (--jobs). With
--keep-dumps DIR --reuse, a run whose deck and dump are already in DIR is
read, not run again (scripts/make_report.py builds on this). Run on demand,
not from ctest; the ctest covers the cheaper families.

The exact solutions are evaluated here, not interpolated from
tests/oracle_data/ (sampled every 0.005, too coarse at 200 cells, and the
Sod file marks no jumps): Sod and LeBlanc by an exact Riemann solver, planar
Noh and the Saltzman piston in closed form. Sedov is the exception:
ExactPack's profile in tests/oracle_data/sedov.json, at ExactPack's own
evaluation points (every 5.7e-4) with the shock as a jump; Guderley too,
tests/oracle_data/guderley.json (ExactPack, rescaled to Caramana-Whalen
time) at t = 0.6 and 0.9. Kidder is a closed
form, with no oracle file. The others agree with the oracle files
at their sample points (--check-oracles); for LeBlanc that compares this
solver with ExactPack's, an independent evaluation.

Usage:
  python3 scripts/convergence.py [--problems sod noh saltzman leblanc leblanc_layer sedov
                                              kidder guderley]
      [--sizes N ...] [--orders 1 2] [--limiter sp-v] [--jobs 8] [--plot convergence.png]
      [--markdown] [--hydro-run build/src/app/hydro_run] [--keep-dumps DIR [--reuse]]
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


def oracle_profile(name, field="density", t=None):
    """A radial profile from tests/oracle_data/<name>.json, linear between
    samples except across its "jumps", where a point takes the sample on its
    own side (as the ctest's exact_at). Beyond the last sample, the last.
    With t, the file's profile at time t (its "profiles", as guderley.json)."""
    oracle = json.loads((REPO / "tests" / "oracle_data" / f"{name}.json").read_text())
    if t is not None:
        oracle = next(p for p in oracle["profiles"] if p["t"] == t)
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
    tests/oracle_data/sedov.json, sampled at ExactPack's own evaluation
    points (every 5.7e-4; Task 46b) with the shock at r = 1.0000005 as a
    jump. Interpolated, not solved here: ExactPack's integrals are not worth
    repeating, it interpolates linearly between those points itself, and
    they are 17 per cell of the 120 mesh."""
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


# Guderley (decisions.md, "v0.3 test problems"; Task 24): gamma = 1.4, a cold
# gas at rest inside a converging shock at r = 1 at t = 0, reaching the axis
# at GUDERLEY_TC; r_s(t) = (1 - t / t_c)^(1 / lambda) before that. Compared on
# r <= 1 at t = 0.6 (the converging shock at 0.2607) and t = 0.9 (after the
# reflection); the decks dump every 0.1 up to 0.7 for the shock's trajectory.
GUDERLEY_GAMMA, GUDERLEY_TC, GUDERLEY_LAMBDA = 1.4, 0.750024322, 1.1971414301234187
GUDERLEY_TIMES, GUDERLEY_WINDOW = (0.6, 0.9), 1.0
GUDERLEY_TRAJECTORY = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
# The shock: where a ray's density first crosses halfway between the gas
# ahead (1) and just behind the shock (6, the strong-shock jump (g+1)/(g-1)).
GUDERLEY_SHOCK_LEVEL = 3.5
_GUDERLEY = {}


def guderley_shock(t):
    """The converging shock's radius at t < GUDERLEY_TC."""
    return (1.0 - t / GUDERLEY_TC) ** (1.0 / GUDERLEY_LAMBDA)


def guderley_exact(r, t=0.6):
    """Guderley's density at radius r, time t in (0.6, 0.9), from
    tests/oracle_data/guderley.json (sampled every 0.001, the shocks as
    jumps)."""
    if t not in _GUDERLEY:
        _GUDERLEY[t] = oracle_profile("guderley", t=t)
    return _GUDERLEY[t](r)


EXACT = {"sod": sod_exact, "noh": noh_exact, "saltzman": saltzman_exact,
         "leblanc": leblanc_exact, "leblanc_layer": leblanc_exact, "sedov": sedov_exact,
         "kidder": kidder_exact, "guderley": guderley_exact}
RADIAL = {"sedov", "kidder", "guderley"}
# The rest: --sizes. leblanc_layer's n is the base mesh (cells 9/n away from
# the layer [2.96, 3], which is refined x64).
SIZES = {"leblanc": [225, 450, 900], "leblanc_layer": [225, 450, 900],
         "sedov": [30, 60, 120], "kidder": [10, 20, 40], "guderley": [50, 100, 200]}
# Not compared with an oracle file by --check-oracles: leblanc_layer's is
# leblanc's, sedov's and guderley's exact solutions are their oracle files,
# kidder has none.
ORACLE = {"leblanc_layer": "leblanc", "sedov": "sedov", "kidder": None, "guderley": "guderley"}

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
# Guderley at the finest resolution, 100 (Luca, 2026-12-12: 200 to t = 0.9
# would take ~6 h and ~31 h of CPU, so 200 runs to t = 0.6 only, for the
# rates there; Task 25): the converging-shock radius at t = 0.6 within 0.02
# of guderley_shock(0.6) = 0.2607.
GUDERLEY_SHOCK_TOL = 0.02
GUDERLEY_SHORT = {200}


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


def radial_l1_density_error(dump, exact, window=math.inf):
    """sum_c |rho_c - rho(r_c)| V_c / L_z, r_c the radius of the centroid
    (node average) in x-y, L_z the slab's thickness (decisions.md, "Error
    metric"); over the cells with r_c <= window."""
    cells = dump["cells"]
    lz = max(dump["nodes"]["z"]) - min(dump["nodes"]["z"])
    return sum(abs(r - exact(rc)) * v / lz for rc, v, r in
               zip(cell_radii(dump), cells["volume"], cells["density"]) if rc <= window)


def ring_spread(dump, n_r):
    """The largest spread (max - min) of cell density over a ring of a polar
    mesh with n_r cells in r (cell i + n_r j, ring i, the structured mesh's
    numbering: Guderley stays on it, decisions.md): Guderley's symmetry
    measure. Radial bins (symmetry_spread) do not work on it: the rings
    compress by up to 75 in density, so a bin of the initial cell width holds
    several rings, across the shock."""
    rho = dump["cells"]["density"]
    rings = len(rho) // n_r
    return max(max(rho[j * n_r + i] for j in range(rings)) -
               min(rho[j * n_r + i] for j in range(rings)) for i in range(n_r))


def ray_shock_radii(dump, n_r, level):
    """Per ray j of a polar mesh with n_r cells in r (cell i + n_r j, the
    structured mesh's numbering, as ring_spread): the
    radius where the density first exceeds level going out from the axis,
    linear between the two cells' centroid radii (the first cell's radius if
    it already does)."""
    radii, rho = cell_radii(dump), dump["cells"]["density"]
    shocks = []
    for j in range(len(rho) // n_r):
        ray = [(radii[j * n_r + i], rho[j * n_r + i]) for i in range(n_r)]
        k = next(i for i, (_, d) in enumerate(ray) if d > level)
        if k == 0:
            shocks.append(ray[0][0])
            continue
        (r0, d0), (r1, d1) = ray[k - 1], ray[k]
        shocks.append(r0 + (level - d0) / (d1 - d0) * (r1 - r0))
    return shocks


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
    """Mean radius of the nodes on the inner and outer surfaces of a polar
    mesh with n_r cells in r: the len(nodes) / (n_r + 1) nodes of smallest
    and of largest radius. Kidder's flow keeps its rings in order, so these
    are the surfaces' nodes whatever the producer's numbering."""
    nodes = dump["nodes"]
    radii = sorted(math.hypot(x, y) for x, y in zip(nodes["x"], nodes["y"]))
    per_ring = len(radii) // (n_r + 1)
    inner, outer = radii[:per_ring], radii[-per_ring:]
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


def run_one(hydro_run, problem, n, order, work, limiter="sp-v", reuse=False, family=None):
    """One run of decks/convergence/<family>_<n>.json (family defaults to
    problem; another family is the problem's on another mesh, measured as
    problem's), its deck, dump and log (stdout and stderr) kept in work."""
    work = pathlib.Path(work).resolve()  # the deck's dump paths, the same from any cwd
    family = family or problem
    deck = json.loads((DECKS / f"{family}_{n}.json").read_text())
    if problem == "guderley" and n in GUDERLEY_SHORT:
        deck["time"]["t_end"] = GUDERLEY_TIMES[0]
        deck["output"]["dumps"] = [d for d in deck["output"]["dumps"]
                                   if d["t"] < GUDERLEY_TIMES[0]]
    deck.setdefault("scheme", {})["order"] = order
    if order == 2:
        deck["scheme"]["limiter"] = limiter
    deck_path = work / f"{family}_{n}_o{order}.json"
    dump_path = work / f"{family}_{n}_o{order}_dump.json"
    # The deck moves to work: its input files by absolute path, its
    # intermediate dumps into work (<family>_<n>_o<order>_t<t>_dump.json).
    initial = deck["initial"]
    if "radial_profile" in initial:
        initial["radial_profile"] = str((DECKS / initial["radial_profile"]).resolve())
    for d in deck.get("output", {}).get("dumps", []):
        d["path"] = str(work / f"{family}_{n}_o{order}_t{d['t']}_dump.json")
    text = json.dumps(deck)
    if (reuse and dump_path.exists() and deck_path.exists()
            and deck_path.read_text() == text):
        elapsed = None  # the dump of an earlier run of this very deck
    else:
        dump_path.unlink(missing_ok=True)
        deck_path.write_text(text)
        start = time.time()
        proc = subprocess.run([str(hydro_run), str(deck_path), str(dump_path)],
                              capture_output=True, text=True)
        elapsed = time.time() - start
        (work / f"{family}_{n}_o{order}.log").write_text(proc.stdout + proc.stderr)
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
    if problem == "guderley":
        # The final dump is t = 0.9 (0.6 on GUDERLEY_SHORT meshes); the rest
        # are the intermediate dumps.
        dumps = {d["t"]: json.loads(pathlib.Path(d["path"]).read_text())
                 for d in deck["output"]["dumps"]}
        dumps[deck["time"]["t_end"]] = dump
        early, late = GUDERLEY_TIMES
        result["l1"] = radial_l1_density_error(
            dumps[early], lambda r: guderley_exact(r, early), GUDERLEY_WINDOW)
        n_r = deck["mesh"]["cells"][0]
        shocks = {t: ray_shock_radii(dumps[t], n_r, GUDERLEY_SHOCK_LEVEL)
                  for t in GUDERLEY_TRAJECTORY if t in dumps}
        result["shock"] = sum(shocks[early]) / len(shocks[early])
        result["shock_spread"] = max(shocks[early]) - min(shocks[early])
        result["trajectory"] = max(abs(sum(s) / len(s) - guderley_shock(t))
                                   for t, s in shocks.items())
        if late in dumps:
            result["l1_late"] = radial_l1_density_error(
                dumps[late], lambda r: guderley_exact(r, late), GUDERLEY_WINDOW)
            result["peak"] = max(dumps[late]["cells"]["density"])
            result["spread"] = ring_spread(dumps[late], n_r)
    return result


# Display names and the resolution each family's n counts.
NAMES = {"sod": "Sod", "noh": "Noh", "saltzman": "Saltzman", "leblanc": "LeBlanc, uniform",
         "leblanc_layer": "LeBlanc, refined layer", "sedov": "Sedov", "kidder": "Kidder",
         "guderley": "Guderley"}
RESOLUTION = {"leblanc_layer": "base cells", "sedov": "cells per side", "kidder": "cells in r",
              "guderley": "cells on r in [0, 2]"}


def error_keys(problem):
    """The errors a family is gated on: Guderley's at t = 0.6 and 0.9."""
    return ("l1", "l1_late") if problem == "guderley" else ("l1",)


def key_label(problem, key):
    if problem != "guderley":
        return NAMES[problem]
    return f"{NAMES[problem]}, t = {GUDERLEY_TIMES[key == 'l1_late']}"


def cost(problem, n, order):
    """A rough relative cost of one run, for the order they start in: cells
    times steps, the steps ~n (Guderley's ~n^2 after the collapse, Task 24),
    order 2 ~2-4x."""
    c = n ** 2 if problem in ("sod", "noh", "leblanc", "leblanc_layer") else n ** 3
    if problem == "guderley" and n not in GUDERLEY_SHORT:
        c *= n / 25
    return c * order


def run_all(hydro_run, problems, sizes, orders, work, limiter="sp-v", jobs=8, reuse=False):
    """{(problem, n, order): run_one's result} for every run, in parallel."""
    keys = [(p, n, o) for p in problems for n in sizes[p] for o in orders]
    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        # Costliest runs first, so they don't finish last.
        order = sorted(keys, key=lambda k: -cost(*k))
        futures = {pool.submit(run_one, hydro_run, *k, work, limiter, reuse): k
                   for k in order}
        for future in concurrent.futures.as_completed(futures):
            results[futures[future]] = future.result()
    return results


def rate(results, problem, sizes, i, order, key):
    """The observed rate of key between sizes i - 1 and i, or None."""
    if i == 0:
        return None
    e0 = results[(problem, sizes[i - 1], order)].get(key)
    e1 = results[(problem, sizes[i], order)].get(key)
    if e0 is None or e1 is None:
        return None
    return math.log(e0 / e1) / math.log(sizes[i] / sizes[i - 1])


def table(results, problems, sizes, orders, markdown=False):
    """The L1 errors and rates, one line per run (Markdown: a table, a row
    per family, error and resolution)."""
    lines = []
    if markdown:
        lines.append("| Problem | n | " + " | ".join(f"Order {o} L1 | rate" for o in orders)
                     + " |")
        lines.append("|---|---|" + "---|---|" * len(orders))
        for problem in problems:
            for key in error_keys(problem):
                for i, n in enumerate(sizes[problem]):
                    if key == "l1_late" and n in GUDERLEY_SHORT:
                        continue  # run to t = 0.6 only
                    cols = []
                    for o in orders:
                        r = results[(problem, n, o)]
                        if "error" in r:
                            cols.append("FAILED | ")
                        elif key not in r:
                            cols.append("not run | ")
                        else:
                            q = rate(results, problem, sizes[problem], i, o, key)
                            cols.append(f"{r[key]:.3e} | {'' if q is None else f'{q:.2f}'}")
                    lines.append(f"| {key_label(problem, key)} | {n} | " + " | ".join(cols)
                                 + " |")
        return lines
    for problem in problems:
        lines.append(f"{problem}: L1 density error (rate), steps, time")
        for i, n in enumerate(sizes[problem]):
            cols = []
            for o in orders:
                r = results[(problem, n, o)]
                if "l1" not in r:
                    cols.append(f"order {o}: FAILED, {r['error'].splitlines()[-1][:80]}")
                    continue
                q = rate(results, problem, sizes[problem], i, o, "l1")
                extra = f", shock {r['shock']:.4f}" if "shock" in r else ""
                if "spread" in r and problem != "guderley":
                    extra += f", peak rho {r['peak']:.3f}, spread {r['spread']:.3f}"
                if "radii" in r:
                    extra += (f", radii {r['radii'][0]:.5f} {r['radii'][1]:.5f}, "
                              f"entropy {r['entropy']:.2e}")
                if problem == "guderley":
                    extra = (f", shock at 0.6 {r['shock']:.4f} (rays {r['shock_spread']:.1e} "
                             f"apart, trajectory within {r['trajectory']:.4f})")
                    if "l1_late" in r:
                        q_late = rate(results, problem, sizes[problem], i, o, "l1_late")
                        extra = (f", L1 at 0.9 {r['l1_late']:.3e} "
                                 f"({'-' if q_late is None else f'{q_late:.2f}'}){extra}, "
                                 f"peak rho at 0.9 {r['peak']:.2f}, spread {r['spread']:.2f}")
                    else:
                        extra = ", to t = 0.6 only" + extra
                took = "" if r["time"] is None else f" {r['time']:.1f} s"
                cols.append(f"order {o}: {r['l1']:.3e} ({'-' if q is None else f'{q:.2f}'}), "
                            f"{r['steps']} steps{took}{extra}")
            lines.append(f"  {n:>4}  " + "   ".join(cols))
    return lines


def check_gate(results, problems, sizes, orders):
    """The v0.2 and v0.3 gates (roadmap.md) on these runs: (passed, the
    failures and the reported misses, one line each)."""
    ok, notes = True, []

    def fail(message, gated=True):
        nonlocal ok
        ok = ok and not gated
        notes.append(("gate: " if gated else "reported, not gated: ") + message)

    for problem in problems:
        ns = sizes[problem]
        for n in ns:
            for o in orders:
                if "error" in results[(problem, n, o)]:
                    fail(f"{problem} at {n}, order {o} did not reach its final time")
        for key in error_keys(problem):
            for o in orders:  # item 2: the error falls with resolution
                pts = [(n, results[(problem, n, o)].get(key)) for n in ns]
                pts = [(n, e) for n, e in pts if e is not None]
                for (n0, e0), (n1, e1) in zip(pts, pts[1:]):
                    if not e1 < e0:
                        fail(f"{key_label(problem, key)}, order {o}: L1 {e1:.3e} at {n1} not "
                             f"below {e0:.3e} at {n0}")
            if 1 in orders and 2 in orders:
                for n in ns:
                    e1, e2 = (results[(problem, n, o)].get(key) for o in (1, 2))
                    if e1 is None and e2 is None and key == "l1_late" and n in GUDERLEY_SHORT:
                        continue  # run to t = 0.6 only
                    if e1 is None or e2 is None or not e2 < e1:
                        fail(f"{key_label(problem, key)} at {n}: order 2 not below order 1")
        finest = ns[-1]
        if problem.startswith("leblanc"):
            for o in orders:
                shock = results[(problem, finest, o)].get("shock")
                if shock is None or abs(shock - LEBLANC_SHOCK) > LEBLANC_SHOCK_TOL:
                    fail(f"{problem} at {finest}, order {o}: shock at {shock}, not within "
                         f"{LEBLANC_SHOCK_TOL} of {LEBLANC_SHOCK}", problem in GATED_SHOCK)
        if problem == "sedov":
            for o in orders:
                shock = results[(problem, finest, o)].get("shock")
                if shock is None or abs(shock - SEDOV_SHOCK) > SEDOV_SHOCK_TOL:
                    fail(f"sedov at {finest}, order {o}: shock at {shock}, not within "
                         f"{SEDOV_SHOCK_TOL} of {SEDOV_SHOCK}")
        if problem == "kidder":
            h = kidder_h(KIDDER_TAU1)
            for o in orders:
                r = results[(problem, finest, o)]
                for name, got, want in zip(("inner", "outer"), r.get("radii", (None, None)),
                                           (h * KIDDER_R[0], h * KIDDER_R[1])):
                    if got is None or abs(got / want - 1.0) > KIDDER_RADIUS_TOL:
                        fail(f"kidder at {finest}, order {o}: {name} radius {got}, not within "
                             f"{KIDDER_RADIUS_TOL:.0%} of {want}")
                entropy = r.get("entropy")
                if entropy is None or entropy > KIDDER_ENTROPY_TOL:
                    fail(f"kidder at {finest}, order {o}: max |P / rho^gamma - 1| = {entropy}, "
                         f"above {KIDDER_ENTROPY_TOL}", o == 2)
            if 1 in orders and 2 in orders and len(ns) > 1:
                rates = [rate(results, problem, ns, len(ns) - 1, o, "l1") for o in (1, 2)]
                if None in rates or not rates[1] > rates[0]:
                    fail(f"kidder {ns[-2]} -> {ns[-1]}: order-2 rate {rates[1]} not above the "
                         f"order-1 rate {rates[0]}")
        if problem == "guderley":
            full = [n for n in ns if n not in GUDERLEY_SHORT]
            for o in orders if full else ():
                shock = results[(problem, full[-1], o)].get("shock")
                if shock is None or abs(shock - guderley_shock(0.6)) > GUDERLEY_SHOCK_TOL:
                    fail(f"guderley at {full[-1]}, order {o}: shock at 0.6 at {shock}, not "
                         f"within {GUDERLEY_SHOCK_TOL} of {guderley_shock(0.6):.4f}")
    return ok, notes


def plot(results, problems, sizes, orders, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator

    # Reference palette (dataviz skill), light mode: categorical slots 1-2,
    # recessive axes and grid, text in ink tokens. Guderley's t = 0.9 dashed.
    colors = {1: "#2a78d6", 2: "#eb6834"}
    markers = {1: "o", 2: "s"}
    ink, muted, grid, surface = "#0b0b0b", "#898781", "#e1e0d9", "#fcfcfb"
    columns = min(len(problems), 4)
    rows = -(-len(problems) // columns)
    fig, axes = plt.subplots(rows, columns, figsize=(4.2 * columns, 3.6 * rows),
                             facecolor=surface, squeeze=False)
    for ax in axes.flat[len(problems):]:
        ax.set_visible(False)
    for ax, problem in zip(axes.flat, problems):
        ax.set_facecolor(surface)
        for key in error_keys(problem):
            for order in orders:
                pts = [(n, results[(problem, n, order)][key]) for n in sizes[problem]
                       if key in results[(problem, n, order)]]
                if not pts:
                    continue
                label = f"order {order}"
                if problem == "guderley":
                    label += f", t = {GUDERLEY_TIMES[key == 'l1_late']}"
                ax.plot(*zip(*pts), color=colors[order], marker=markers[order],
                        markersize=7, linewidth=2, linestyle="--" if key == "l1_late" else "-",
                        markerfacecolor=colors[order] if key == "l1" else surface,
                        label=label)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(sizes[problem])
        ax.set_xticklabels([str(n) for n in sizes[problem]])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_title(NAMES[problem], color=ink, fontsize=11, loc="left")
        ax.set_xlabel(RESOLUTION.get(problem, "cells along the flow"), color=muted)
        ax.grid(True, color=grid, linewidth=0.8)
        ax.tick_params(colors=muted)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(muted)
        if problem == "guderley" or ax is axes.flat[min(len(problems), columns) - 1]:
            ax.legend(frameon=False, labelcolor=ink, fontsize=8 if problem == "guderley" else 10)
    for row in axes:
        row[0].set_ylabel("L1 density error", color=muted)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor=surface)
    print(f"wrote {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--problems", nargs="+", choices=list(EXACT),
                        default=list(EXACT))
    parser.add_argument("--sizes", type=int, nargs="+", default=None,
                        help="cells along the flow (default 50 100 200, LeBlanc 225 450 900, "
                             "Sedov 30 60 120, Kidder 10 20 40 in r; Guderley 50 100 200 on "
                             "[0, 2], 200 to t = 0.6 only)")
    parser.add_argument("--orders", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument("--limiter", choices=["sp-v", "none"], default="sp-v",
                        help="order 2's limiter (default sp-v, the gate's)")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("--plot", type=pathlib.Path, default=None,
                        help="write a PNG of error against resolution")
    parser.add_argument("--markdown", action="store_true",
                        help="print the table as Markdown (for vv_catalog.md)")
    parser.add_argument("--keep-dumps", type=pathlib.Path, default=None,
                        help="write the decks, dumps and logs here (<problem>_<n>_o<order>_dump"
                             ".json, .log) instead of a temporary directory, e.g. for "
                             "plot_comparison.py")
    parser.add_argument("--reuse", action="store_true",
                        help="with --keep-dumps: read the dump of a run whose deck is "
                             "unchanged there instead of running it again")
    parser.add_argument("--check-oracles", action="store_true",
                        help="compare the exact solutions with tests/oracle_data and exit")
    args = parser.parse_args()
    if args.check_oracles:
        check_oracles()
        return
    if args.reuse and args.keep_dumps is None:
        parser.error("--reuse needs --keep-dumps")

    sizes = {p: args.sizes or SIZES.get(p, [50, 100, 200]) for p in args.problems}
    with tempfile.TemporaryDirectory() as tmp:
        work = args.keep_dumps or pathlib.Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        results = run_all(args.hydro_run, args.problems, sizes, args.orders, work,
                          args.limiter, args.jobs, args.reuse)
    print("\n".join(table(results, args.problems, sizes, args.orders, args.markdown)))
    gate_ok, notes = check_gate(results, args.problems, sizes, args.orders)
    for note in notes:
        print("  " + note)
    if 1 in args.orders and 2 in args.orders:
        print("gate (every run to its final time, errors falling, order 2 below order 1 "
              "everywhere, LeBlanc layer, Sedov and Guderley shock bounds, Kidder radii, "
              "order-2 entropy and rates):", "PASS" if gate_ok else "FAIL")
    if args.plot:
        plot(results, args.problems, sizes, args.orders, args.plot)
    sys.exit(0 if gate_ok else 1)


if __name__ == "__main__":
    main()
