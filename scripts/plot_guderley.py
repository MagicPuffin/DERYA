#!/usr/bin/env python3
"""Guderley's converging shock: profiles at t = 0.6 and 0.9, and the shock's trajectory.

Draws every cell's density, radial velocity and pressure against its
centroid radius on the compared window r <= 1, at t = 0.6 (the converging
shock) and t = 0.9 (after the reflection), over the exact profiles of
tests/oracle_data/guderley.json; and the converging shock's radius (each
ray's crossing of rho = 3.5, averaged over the rays, as convergence.py)
at t = 0.1, ..., 0.7 over r_s(t) = (1 - t / t_c)^(1 / lambda). Both orders
(order 2 with SP-V). Takes the dumps of `convergence.py --problems guderley
--keep-dumps DIR` (--dumps DIR), else runs decks/convergence/guderley_<n>.json
itself. Run on demand, not from ctest.

Usage:
  python3 scripts/plot_guderley.py [--size 100] [--dumps DIR]
      [--hydro-run build/src/app/hydro_run] [-o docs/figures/profiles_guderley_100.png]
"""
import argparse
import json
import math
import pathlib
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import convergence as cv  # noqa: E402

REPO = pathlib.Path(__file__).parent.parent
# Categorical series colors in fixed order (dataviz default palette, light),
# as plot_comparison.py; the exact solution in ink.
SERIES = ["#2a78d6", "#eb6834"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"


def dumps_of(work, n, order):
    """{t: dump} of one run in work, as convergence.run_one names them."""
    deck = json.loads((work / f"guderley_{n}_o{order}.json").read_text())
    out = {d["t"]: json.loads(pathlib.Path(d["path"]).read_text())
           for d in deck["output"]["dumps"]}
    out[deck["time"]["t_end"]] = json.loads(
        (work / f"guderley_{n}_o{order}_dump.json").read_text())
    return deck["mesh"]["cells"][0], out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--size", type=int, default=100, help="cells on r in [0, 2]")
    parser.add_argument("--dumps", type=pathlib.Path, default=None,
                        help="convergence.py --keep-dumps directory with both orders")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("-o", "--output", type=pathlib.Path, default=None)
    args = parser.parse_args()
    n = args.size
    output = args.output or REPO / "docs" / "figures" / f"profiles_guderley_{n}.png"

    with tempfile.TemporaryDirectory() as tmp:
        work = args.dumps or pathlib.Path(tmp)
        runs = []
        for order in (1, 2):
            if args.dumps is None:
                result = cv.run_one(args.hydro_run, "guderley", n, order, work)
                if "error" in result:
                    raise SystemExit(f"order {order}: {result['error']}")
            runs.append((f"order {order}" + (", SP-V" if order == 2 else ""),
                         *dumps_of(work, n, order)))

    oracle = json.loads((REPO / "tests" / "oracle_data" / "guderley.json").read_text())
    exact = {p["t"]: p for p in oracle["profiles"]}
    fields = [("density", "density"), ("velocity", "radial velocity"), ("pressure", "pressure")]
    fig = plt.figure(figsize=(15, 7.4))
    grid = fig.add_gridspec(2, 4)
    for row, t in enumerate(cv.GUDERLEY_TIMES):
        ex = exact[t]
        keep = [i for i, r in enumerate(ex["x"]) if r <= cv.GUDERLEY_WINDOW]
        for col, (key, label) in enumerate(fields):
            ax = fig.add_subplot(grid[row, col])
            ax.plot([ex["x"][i] for i in keep], [ex[key][i] for i in keep], color=INK, lw=1.2,
                    label="exact", zorder=3)
            for k, (name, _, dumps) in enumerate(runs):
                cells = dumps[t]["cells"]
                r = np.hypot(cells["centroid_x"], cells["centroid_y"])
                if key == "density":
                    v = np.array(cells["density"])
                elif key == "pressure":
                    v = np.array(cells["pressure"])
                else:
                    v = (np.array(cells["velocity_x"]) * cells["centroid_x"] +
                         np.array(cells["velocity_y"]) * cells["centroid_y"]) / r
                inside = r <= cv.GUDERLEY_WINDOW
                ax.plot(r[inside], v[inside], "o", ms=3, mfc=SERIES[k], mec="white", mew=0.3,
                        label=name, zorder=2)
            ax.set_title(f"{label.capitalize()}, t = {t}", color=INK, fontsize=11, loc="left")
            ax.set_xlabel("r", color=MUTED)
            style(ax)
            if row == 0 and col == 0:
                ax.legend(frameon=False, labelcolor=INK)

    ax = fig.add_subplot(grid[:, 3])
    t = np.linspace(0.0, cv.GUDERLEY_TC, 300)
    ax.plot(t, [cv.guderley_shock(x) for x in t], color=INK, lw=1.2, label="exact r_s(t)",
            zorder=3)
    for k, (name, n_r, dumps) in enumerate(runs):
        ts = list(cv.GUDERLEY_TRAJECTORY)
        radii = [np.mean(cv.ray_shock_radii(dumps[x], n_r, cv.GUDERLEY_SHOCK_LEVEL)) for x in ts]
        ax.plot(ts, radii, "o", ms=8, mfc=SERIES[k], mec="white", mew=0.6, label=name,
                zorder=2)
    ax.set_title("Converging shock radius", color=INK, fontsize=11, loc="left")
    ax.set_xlabel("t", color=MUTED)
    ax.set_ylabel(f"r where rho first exceeds {cv.GUDERLEY_SHOCK_LEVEL}", color=MUTED)
    style(ax)
    ax.legend(frameon=False, labelcolor=INK)
    fig.suptitle(f"Guderley's converging shock, {3 * n // 2} x {2 * n // 5} cells on r in "
                 f"[0, 3] (compared on r <= {cv.GUDERLEY_WINDOW:g})", color=INK)
    fig.tight_layout()
    fig.savefig(output, dpi=110)
    print(f"wrote {output}")


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.tick_params(colors=MUTED)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


if __name__ == "__main__":
    main()
