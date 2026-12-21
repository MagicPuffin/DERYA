#!/usr/bin/env python3
"""Sod in indirect Euler mode against the Lagrangian run (paper Sec. 6.2, Fig. 19).

Runs hydro_run on decks/sod_euler.json (200 x 4 x 4 cubic cells, order-2
hydro, every step remapped back to the initial mesh) with first- and
second-order remap, and the same mesh in Lagrange mode, and draws the density
of every cell against its centroid x over the exact solution: the whole tube
and a close-up of the shocked region, as the paper's Fig. 19. Prints each
run's L1 density error (per unit cross-section), steps and remaps (substeps
included), and its 1D-ness: the largest density spread across the 16 cells
of one x column, relative to their mean, and the largest |v_y|, |v_z|. Run on
demand, not from ctest.

Usage:
  python3 scripts/plot_sod_euler.py [--hydro-run build/src/app/hydro_run]
      [-o docs/figures/profiles_sod_euler.png]
"""
import argparse
import json
import pathlib
import re
import subprocess
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import convergence as cv  # noqa: E402

REPO = pathlib.Path(__file__).parent.parent
# Categorical series colors in fixed order (dataviz default palette, light),
# as plot_comparison.py; the exact solution in ink.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"
# The close-up of the paper's Fig. 19.
WINDOW = (0.65, 0.90)
DENSITY_RANGE = (0.22, 0.30)


def run(hydro_run, deck, tag, work):
    deck_path, dump_path = work / f"{tag}.json", work / f"{tag}_dump.json"
    deck_path.write_text(json.dumps(deck))
    out = subprocess.run([str(hydro_run), str(deck_path), str(dump_path)], check=True,
                         capture_output=True, text=True)
    remaps = re.search(r"(\d+) remaps", out.stdout + out.stderr)
    return json.loads(dump_path.read_text()), int(remaps.group(1)) if remaps else 0


def column_spread(dump):
    """Largest (max - min) / mean density over the cells of one x column."""
    cells = dump["cells"]
    xc, rho = np.round(np.array(cells["centroid_x"]), 9), np.array(cells["density"])
    worst = 0.0
    for x in np.unique(xc):
        col = rho[xc == x]
        worst = max(worst, (col.max() - col.min()) / col.mean())
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("-o", "--output", type=pathlib.Path,
                        default=REPO / "docs" / "figures" / "profiles_sod_euler.png")
    args = parser.parse_args()

    euler = json.loads((REPO / "decks" / "sod_euler.json").read_text())
    lagrange = dict(euler, ale={"mode": "lagrange"})
    cases = [("Lagrange", lagrange),
             ("Euler, remap order 1", dict(euler, ale={"mode": "euler", "remap_order": 1})),
             ("Euler, remap order 2", dict(euler, ale={"mode": "euler", "remap_order": 2}))]
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        for k, (label, deck) in enumerate(cases):
            runs.append((label, *run(args.hydro_run, deck, f"case{k}", pathlib.Path(tmp))))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, window in zip(axes, [(0.0, 1.0), WINDOW]):
        x = np.linspace(*window, 800)
        ax.plot(x, [cv.sod_exact(v) for v in x], color=INK, lw=1.2, label="exact", zorder=3)
    for k, (label, dump, remaps) in enumerate(runs):
        cells = dump["cells"]
        xc, rho = np.array(cells["centroid_x"]), np.array(cells["density"])
        vt = max(np.abs(cells["velocity_y"]).max(), np.abs(cells["velocity_z"]).max())
        print(f"{label}: L1 {cv.l1_density_error(dump, cv.sod_exact):.4e}, "
              f"{dump['steps']} steps, {remaps} remaps, column spread "
              f"{column_spread(dump):.1e}, max |v_y|, |v_z| {vt:.1e}")
        for ax, window in zip(axes, [(0.0, 1.0), WINDOW]):
            inside = (xc >= window[0]) & (xc <= window[1])
            ax.plot(xc[inside], rho[inside], "o", ms=3 if window == (0.0, 1.0) else 4,
                    mfc=SERIES[k], mec="white", mew=0.4, label=label, zorder=2)
    axes[1].set_xlim(*WINDOW)
    axes[1].set_ylim(*DENSITY_RANGE)
    for ax in axes:
        ax.set_xlabel("x", color=MUTED)
        ax.set_ylabel("density", color=MUTED)
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.tick_params(colors=MUTED)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_title("Sod at t = 0.2, 200 x 4 x 4, order-2 hydro", color=INK, fontsize=11,
                      loc="left")
    axes[1].set_title("shocked region", color=INK, fontsize=11, loc="left")
    axes[0].legend(frameon=False, labelcolor=INK, loc="upper right")
    fig.tight_layout()
    fig.savefig(args.output, dpi=120)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
