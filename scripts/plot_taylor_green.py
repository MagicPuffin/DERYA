#!/usr/bin/env python3
"""Taylor-Green vortex: the mesh and pressure error at t_end, and profiles across y = 1/2.

Draws, for decks/taylor_green.json on n x n x 1 at order 1 and order 2
(unlimited, the thesis's scheme): the order-2 mesh at t_end, each cell
coloured by its pressure error p_c - p(x_c) (Georges' thesis Eq. 3.5); and
every cell whose centroid is within half a cell (1 / 2n) of y = 1/2 at
t_end: its pressure and y-velocity against x, over the exact stationary
profiles on y = 1/2, p = (rho c1^2 / 4) (cos(2 pi x) - 1) + c2 and v = -c1
cos(pi x). Both are flat in y there, so the band's own spread in y adds
only O(1/n^2). The cells are not a fixed row: the vortex carries the mesh
round. Runs on the structured mesh, whose numbering the mesh panel
reshapes (the deck's forest matches it to round-off), into DIR/structured
with --dumps DIR, reusing the dumps there, else in a temporary directory.
Run on demand, not from ctest.

Usage:
  python3 scripts/plot_taylor_green.py [--size 40] [--dumps DIR]
      [--hydro-run build/src/app/hydro_run] [-o docs/figures/profiles_taylor_green_<n>.png]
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

import taylor_green_convergence as tgc  # noqa: E402

REPO = pathlib.Path(__file__).parent.parent
# Categorical series colors in fixed order (dataviz default palette, light),
# as plot_comparison.py; the exact solution in ink.
SERIES = ["#2a78d6", "#eb6834"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"
SCHEMES = [("order 1", 1, "none"), ("order 2, unlimited", 2, "none")]


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.tick_params(colors=MUTED)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--size", type=int, default=40, help="cells per side")
    parser.add_argument("--dumps", type=pathlib.Path, default=None,
                        help="keep the runs in DIR/structured (reused, or written)")
    parser.add_argument("--deck", type=pathlib.Path,
                        default=REPO / "decks" / "taylor_green.json")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("-o", "--output", type=pathlib.Path, default=None)
    args = parser.parse_args()
    n = args.size
    output = args.output or REPO / "docs" / "figures" / f"profiles_taylor_green_{n}.png"

    base = json.loads(args.deck.read_text())
    # The mesh panel reshapes the structured mesh's numbering, so these runs
    # are on it (the forest's states match it to round-off, decisions.md,
    # "Ordering"), kept apart from the deck's own runs.
    base["mesh"]["producer"] = "structured"
    tg = tgc.constants(base)
    with tempfile.TemporaryDirectory() as tmp:
        work = (args.dumps or pathlib.Path(tmp)) / "structured"
        work.mkdir(parents=True, exist_ok=True)
        dumps = [tgc.run_one(args.hydro_run, base, n, order, limiter, work, reuse=True)[0]
                 for _, order, limiter in SCHEMES]

    fig, (ax_mesh, ax_p, ax_u) = plt.subplots(1, 3, figsize=(15, 4.6),
                                              gridspec_kw={"width_ratios": [1.15, 1, 1]})
    # The order-2 mesh: level k = 0's nodes are the first (n + 1)^2, node
    # i + (n + 1) j; cell i + n j.
    nodes, cells = dumps[1]["nodes"], dumps[1]["cells"]
    x = np.reshape(nodes["x"][:(n + 1) ** 2], (n + 1, n + 1))
    y = np.reshape(nodes["y"][:(n + 1) ** 2], (n + 1, n + 1))
    err = np.reshape([p - tgc.exact_pressure(tg, cx, cy) for p, cx, cy in
                      zip(cells["pressure"], cells["centroid_x"], cells["centroid_y"])], (n, n))
    bound = np.abs(err).max()
    mesh = ax_mesh.pcolormesh(x, y, err, cmap="RdBu_r", vmin=-bound, vmax=bound,
                              edgecolors=GRID if n <= 20 else "face", linewidth=0.2)
    ax_mesh.axhline(0.5, color=INK, lw=0.8, ls="--")
    ax_mesh.set_aspect("equal")
    ax_mesh.set_title("Order 2 mesh, pressure error", color=INK, fontsize=11, loc="left")
    ax_mesh.set_xlabel("x", color=MUTED)
    ax_mesh.set_ylabel("y", color=MUTED)
    ax_mesh.tick_params(colors=MUTED)
    fig.colorbar(mesh, ax=ax_mesh, label="p - p exact")

    s = np.linspace(0.0, 1.0, 400)
    ax_p.plot(s, [tgc.exact_pressure(tg, x, 0.5) for x in s], color=INK, lw=1.2,
              label="exact", zorder=3)
    ax_u.plot(s, -tg["c1"] * np.cos(math.pi * s), color=INK, lw=1.2, label="exact", zorder=3)
    for k, ((label, _, _), dump) in enumerate(zip(SCHEMES, dumps)):
        c = dump["cells"]
        band = [i for i, cy in enumerate(c["centroid_y"]) if abs(cy - 0.5) < 0.5 / n]
        xs = [c["centroid_x"][i] for i in band]
        ax_p.plot(xs, [c["pressure"][i] for i in band], "o", ms=4, mfc=SERIES[k],
                  mec="white", mew=0.4, label=label, zorder=2)
        ax_u.plot(xs, [c["velocity_y"][i] for i in band], "o", ms=4, mfc=SERIES[k],
                  mec="white", mew=0.4, label=label, zorder=2)
    ax_p.set_title("Pressure, |y - 1/2| < 1/2n", color=INK, fontsize=11, loc="left")
    ax_u.set_title("y-velocity, |y - 1/2| < 1/2n", color=INK, fontsize=11, loc="left")
    for ax in (ax_p, ax_u):
        ax.set_xlabel("x", color=MUTED)
        style(ax)
        ax.legend(frameon=False, labelcolor=INK)
    fig.suptitle(f"Taylor-Green vortex at t = {dumps[1]['t']:g}, {n} x {n} cells", color=INK)
    fig.tight_layout()
    fig.savefig(output, dpi=110)
    print(f"wrote {output}")


if __name__ == "__main__":
    main()
