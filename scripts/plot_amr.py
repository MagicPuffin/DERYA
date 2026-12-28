#!/usr/bin/env python3
"""The v0.4 gate's AMR runs against their comparators (paper Secs. 6.2-6.4).

Reads the dumps and logs of scripts/amr_gate.py's runs (--dumps, its --work
directory) and draws one problem's figure, both modes:
- sod: the density of each x column (the mean of its cells) against x over
  the exact solution, the whole tube and close-ups of the rarefaction's
  tail, the contact and the shock, as the paper's Figs. 21-22; under each
  panel, the AMR runs' refinement level along x;
- woodward_colella: the same against the uniform 500 x 4 x 4 Lagrangian
  reference, the whole tube and close-ups of the contact region and the
  density spike, as Figs. 25-26 (the window the L1 leaves out shaded);
- sedov: the final meshes of Lagrange-AMR and Euler-AMR (Ao2) over the
  quarter plane, coloured by density (Fig. 28), every cell's density against
  its radius over the exact solution and v0.3's uniform 120 at order 2
  (--uniform; Fig. 29), and the cell count over time. The dumps have no
  connectivity: the Euler mesh's cells are squares of their level's size on
  its lattice, drawn exactly (their total area checked against the box's),
  while a Lagrangian cell is drawn as its centroid's Voronoi region among
  the x-y columns' centroids (mirrored across the walls, so the regions
  tile the box): an approximation of its shape, not the mesh itself.
A cell's level comes from its centroid's height in the slab: every gate
deck's base mesh is one cell thick and a refined column is refined through
the slab (decisions.md, "Thin slab on the forest"), so a level-l cell's
centroid sits at an odd multiple of 1/2^(l+1) of the thickness. Run on
demand, not from ctest; make_report.py calls it.

Usage:
  python3 scripts/plot_amr.py sod|woodward_colella|sedov --dumps DIR
      [--uniform sedov_120_o2_dump.json] -o PNG
"""
import argparse
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy.spatial import Voronoi  # noqa: E402

import amr_gate  # noqa: E402
import convergence as cv  # noqa: E402

# Categorical series colors in fixed order (dataviz default palette, light),
# as plot_comparison.py; the exact solution and the reference in ink.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
# A shape per slab series too (uniform, Ao2, Adiff), so that coinciding
# points stay apart: at level 2 an AMR run's columns are the uniform run's.
MARKERS = ["o", "D", "^"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"
# The palette's sequential blue, light to dark, for density maps.
SEQUENTIAL = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
LMAX = 2
MODES = [("Lagrange-AMR", ""), ("Euler-AMR", "_euler")]
# Close-ups: Sod's rarefaction tail, contact and shock at t = 0.2;
# Woodward-Colella's (the paper's Fig. 25) contact region and spike.
SOD_WINDOWS = [(0.0, 1.0), (0.42, 0.56), (0.62, 0.75), (0.80, 0.90)]
WC_WINDOWS = [(0.0, 1.0), (0.58, 0.66), (0.74, 0.82)]


def load(dumps, name):
    return json.loads((dumps / f"{name}_dump.json").read_text())


def levels(dump):
    """Each cell's refinement level, from its centroid's height in the slab."""
    z = np.array(dump["cells"]["centroid_z"])
    nodes = np.array(dump["nodes"]["z"])
    s = (z - nodes.min()) / (nodes.max() - nodes.min())
    level = np.full(len(s), -1)
    for lev in range(LMAX + 1):
        f = s * 2 ** lev
        level[(level < 0) & (np.abs(f - np.floor(f) - 0.5) < 1e-3)] = lev
    if (level < 0).any():
        raise SystemExit("a cell's centroid is at no level's height: not a gate slab")
    return level


def columns(dump, xy=False):
    """The x (or x-y) columns of a slab: their centroid, mean density, level."""
    cells = dump["cells"]
    key = (lambda x, y: (x, y)) if xy else (lambda x, y: x)
    rho = np.array(cells["density"])
    level = levels(dump)
    out = []
    for k, group in amr_gate.columns(dump, key).items():
        out.append((*(k if xy else (k,)), rho[group].mean(), level[group].max()))
    return np.array(sorted(out))


def lattice_squares(cols, box, base):
    """The Euler mesh's x-y cells: each column's square of its level's size,
    on the lattice its centroid is in (the node average of a cell with
    hanging nodes is off its centre by less than a quarter of its side)."""
    (x0, y0), (x1, y1) = box
    h = base / 2.0 ** cols[:, 3]
    cx = x0 + (np.floor((cols[:, 0] - x0) / h) + 0.5) * h
    cy = y0 + (np.floor((cols[:, 1] - y0) / h) + 0.5) * h
    if abs((h * h).sum() / ((x1 - x0) * (y1 - y0)) - 1) > 1e-9:
        raise SystemExit("the squares do not tile the box: not an Euler mesh")
    return [[(x - d, y - d), (x + d, y - d), (x + d, y + d), (x - d, y + d)]
            for x, y, d in zip(cx, cy, h / 2)]


def voronoi_regions(cols, box, base):
    """Each column centroid's Voronoi region in the box, its walls mirroring
    the centroids so the regions tile it."""
    (x0, y0), (x1, y1) = box
    p = cols[:, :2]
    images = [p, p * [-1, 1] + [2 * x0, 0], p * [-1, 1] + [2 * x1, 0],
              p * [1, -1] + [0, 2 * y0], p * [1, -1] + [0, 2 * y1]]
    v = Voronoi(np.vstack(images))
    return [v.vertices[v.regions[v.point_region[i]]] for i in range(len(p))]


def style(ax, xlabel=None, ylabel=None):
    if xlabel:
        ax.set_xlabel(xlabel, color=MUTED)
    if ylabel:
        ax.set_ylabel(ylabel, color=MUTED)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.tick_params(colors=MUTED)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def slab_figure(dumps, title, windows, runs, reference, legend, shade=None):
    """A row of density panels per mode, a level strip under each panel.
    runs(suffix): [(label, name, is_amr)], the uniform run first, the gated
    AMR run drawn on top; reference: (label, x -> rho), drawn in ink."""
    ncol = len(windows)
    fig = plt.figure(figsize=(3.6 * ncol + 1.0, 8.8))
    grid = fig.add_gridspec(5, ncol, height_ratios=[3, 0.8, 0.45, 3, 0.8], hspace=0.12,
                            wspace=0.28)
    ref_label, ref_rho = reference
    first = {}
    for row, (mode, suffix) in enumerate(MODES):
        data = [(label, columns(load(dumps, name)), amr)
                for label, name, amr in runs(suffix)]
        for col, window in enumerate(windows):
            ax = fig.add_subplot(grid[3 * row, col], sharex=first.get(col))
            first.setdefault(col, ax)
            strip = fig.add_subplot(grid[3 * row + 1, col], sharex=ax)
            x = np.linspace(*window, 1500)
            exact = np.array([ref_rho(v) for v in x])
            ax.plot(x, exact, color=INK, lw=1.2, label=ref_label, zorder=3)
            lo, hi = exact.min(), exact.max()
            for k, (label, cols, amr) in enumerate(data):
                inside = (cols[:, 0] >= window[0]) & (cols[:, 0] <= window[1])
                ax.plot(cols[inside, 0], cols[inside, 1], MARKERS[k],
                        ms=(3.5 if col == 0 else 4.5) - (k == 1) * 0.5, mfc=SERIES[k],
                        mec="white", mew=0.4, label=label, zorder=(2, 2.4, 2.2)[k])
                if inside.any():
                    lo, hi = min(lo, cols[inside, 1].min()), max(hi, cols[inside, 1].max())
                if amr:
                    strip.step(cols[:, 0], cols[:, 2], where="mid", color=SERIES[k], lw=1.4)
            if shade is not None:
                ax.axvspan(*shade, color=GRID, zorder=0, lw=0)
            pad = 0.06 * (hi - lo)
            ax.set_xlim(*window)
            ax.set_ylim(lo - pad, hi + pad)
            strip.set_ylim(-0.3, LMAX + 0.3)
            strip.set_yticks(range(LMAX + 1))
            plt.setp(ax.get_xticklabels(), visible=False)
            if row == 0:
                plt.setp(strip.get_xticklabels(), visible=False)
            style(ax, ylabel="density" if col == 0 else None)
            style(strip, xlabel="x" if row == 1 else None, ylabel="level" if col == 0 else None)
            if col == 0:
                ax.set_title(f"{mode}: {title}", color=INK, fontsize=11, loc="left")
                ax.legend(frameon=False, labelcolor=INK, loc=legend, fontsize=8.5)
    return fig


def sod(dumps):
    def runs(suffix):
        uniform = "uniform 200 x 4 x 4" + (", Euler" if suffix else "")
        return [(uniform, f"sod_200{suffix}", False),
                ("AMR, Ao2 (T = 0.02)", f"sod_amr{suffix}", True),
                ("AMR, Adiff (T = 0.05)", f"sod_amr{suffix}_adiff", True)]
    return slab_figure(dumps, "Sod at t = 0.2, base 50 x 1 x 1, lmax 2", SOD_WINDOWS, runs,
                       ("exact", cv.sod_exact), "upper right")


def woodward_colella(dumps):
    ref = load(dumps, "woodward_colella_500")
    at, pts = amr_gate.profile(ref)
    spike = max(pts, key=lambda p: p[1])[0]

    def runs(suffix):
        uniform = "uniform 125 x 1 x 1" + (", Euler" if suffix else "")
        return [(uniform, f"woodward_colella_125{suffix}", False),
                ("AMR, Ao2 (T = 0.02)", f"woodward_colella_amr{suffix}", True),
                ("AMR, Adiff (T = 0.05)", f"woodward_colella_amr{suffix}_adiff", True)]
    return slab_figure(dumps, "Woodward-Colella at t = 0.038, base 125 x 1 x 1, lmax 2",
                       WC_WINDOWS, runs, ("uniform 500 x 4 x 4, Lagrange", at), "upper left",
                       shade=(spike - amr_gate.WC_WINDOW / 2, spike + amr_gate.WC_WINDOW / 2))


def sedov(dumps, uniform):
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.6), layout="constrained")
    cmap = LinearSegmentedColormap.from_list("sequential", SEQUENTIAL)
    runs = {suffix: load(dumps, f"sedov_amr{suffix}") for _, suffix in MODES}
    deck = json.loads((amr_gate.DECKS / "sedov_amr.json").read_text())["mesh"]
    box = (deck["min"][:2], deck["max"][:2])
    base = (deck["max"][0] - deck["min"][0]) / deck["cells"][0]
    top = max(max(d["cells"]["density"]) for d in runs.values())
    for ax, (mode, suffix) in zip(axes[0], MODES):
        cols = columns(runs[suffix], xy=True)
        cells = (lattice_squares if suffix else voronoi_regions)(cols, box, base)
        mesh = PolyCollection(cells, array=cols[:, 2], cmap=cmap, edgecolors="white",
                              linewidths=0.15)
        mesh.set_clim(0, top)
        image = ax.add_collection(mesh)
        ax.set_xlim(box[0][0], box[1][0])
        ax.set_ylim(box[0][1], box[1][1])
        ax.set_aspect("equal")
        ax.set_title(f"{mode}, Ao2, t = 1" + ("" if suffix else " (Voronoi cells)"),
                     color=INK, fontsize=11, loc="left")
        style(ax, "x", "y")
        ax.grid(False)  # a grid over a mesh reads as its cells
    fig.colorbar(image, ax=axes[0].tolist(), shrink=0.8, label="density")

    ax = axes[1, 0]
    r = np.linspace(0, 1.2, 1500)
    ax.plot(r, [cv.sedov_exact(v) for v in r], color=INK, lw=1.2, label="exact", zorder=3)
    series = ([("v0.3 uniform 120, order 2", json.loads(uniform.read_text()))] if uniform else
              []) + [(f"{mode}, Ao2", runs[suffix]) for mode, suffix in MODES]
    for k, (label, dump) in enumerate(series, start=0 if uniform else 1):
        ax.plot(cv.cell_radii(dump), dump["cells"]["density"], "o", ms=3, mfc=SERIES[k],
                mec="white", mew=0.4, label=label, zorder=2)
    ax.set_xlim(0, 1.2)
    ax.set_title("density against radius", color=INK, fontsize=11, loc="left")
    ax.legend(frameon=False, labelcolor=INK, loc="upper left")
    style(ax, "r", "density")

    ax = axes[1, 1]
    for k, (label, name) in [(1, ("Lagrange-AMR, Ao2", "sedov_amr")),
                             (2, ("Euler-AMR, Ao2", "sedov_amr_euler")),
                             (3, ("Lagrange-AMR, Adiff", "sedov_amr_adiff"))]:
        log = (dumps / f"{name}.log").read_text()
        counts = np.array([(float(t), int(n)) for _, t, n in amr_gate.PROGRESS.findall(log)])
        ax.plot(counts[:, 0], counts[:, 1], color=SERIES[k], lw=2, label=label)
    ax.axhline(120 * 120, color=SERIES[0], lw=1.2, ls="--", label="uniform 120 x 120 x 1")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, None)
    ax.set_title("cells over time", color=INK, fontsize=11, loc="left")
    ax.legend(frameon=False, labelcolor=INK, loc="upper left")
    style(ax, "t", "cells")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("problem", choices=["sod", "woodward_colella", "sedov"])
    parser.add_argument("--dumps", type=pathlib.Path, required=True,
                        help="amr_gate.py's --work directory")
    parser.add_argument("--uniform", type=pathlib.Path, default=None,
                        help="sedov: v0.3's uniform 120 at order 2 (convergence.py's dump)")
    parser.add_argument("-o", "--output", type=pathlib.Path, required=True)
    args = parser.parse_args()
    if args.problem == "sedov":
        fig = sedov(args.dumps, args.uniform)
    else:
        fig = {"sod": sod, "woodward_colella": woodward_colella}[args.problem](args.dumps)
        fig.subplots_adjust(left=0.06, right=0.99, top=0.96, bottom=0.07)
    fig.savefig(args.output, dpi=120)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
