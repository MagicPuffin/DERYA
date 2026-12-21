#!/usr/bin/env python3
"""Sod on a mesh with a 2x jump in resolution (paper Sec. 6.1, Fig. 17).

Runs hydro_run on decks/sod_uneven.json (decks/sod.json's 100 x 2 x 2 forest
with x >= 0.6 refined once, 200 x 4 x 4 there, through hanging nodes) at
both orders, and on the uniform 200 x 4 x 4 at order 2 for reference, and
draws the density of every cell against its centroid x in the shocked
region, over the exact solution. The material that starts at the jump, x =
0.6, is at x = 0.7326 at t = 0.2 (the shock moves it to 0.8504 - 0.2504 /
2.125): Noh's type #2 error sits there. Prints each run's L1 density error
(per unit cross-section) and its densest cell in [0.70, 0.84]. Run on
demand, not from ctest.

Usage:
  python3 scripts/plot_sod_uneven.py [--hydro-run build/src/app/hydro_run]
      [-o docs/figures/profiles_sod_uneven.png]
"""
import argparse
import json
import pathlib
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
# The shocked region, as the paper's Fig. 17.
WINDOW = (0.68, 0.87)
DENSITY_RANGE = (0.24, 0.30)
JUMP_MATERIAL = 0.7326  # where the material from x = 0.6 is at t = 0.2


def run(hydro_run, deck, tag, work):
    deck_path, dump_path = work / f"{tag}.json", work / f"{tag}_dump.json"
    deck_path.write_text(json.dumps(deck))
    subprocess.run([str(hydro_run), str(deck_path), str(dump_path)], check=True,
                   capture_output=True)
    return json.loads(dump_path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("-o", "--output", type=pathlib.Path,
                        default=REPO / "docs" / "figures" / "profiles_sod_uneven.png")
    args = parser.parse_args()

    uneven = json.loads((REPO / "decks" / "sod_uneven.json").read_text())
    uniform = json.loads((REPO / "decks" / "sod.json").read_text())
    uniform["mesh"]["cells"] = [200, 4, 4]
    cases = [("uneven, order 1", uneven, {"order": 1}),
             ("uneven, order 2", uneven, {"order": 2}),
             ("uniform 200 x 4 x 4, order 2", uniform, {"order": 2})]
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        for k, (label, deck, scheme) in enumerate(cases):
            deck = dict(deck, scheme=scheme)
            runs.append((label, run(args.hydro_run, deck, f"case{k}", pathlib.Path(tmp))))

    fig, ax = plt.subplots(figsize=(7, 4.2))
    x = np.linspace(*WINDOW, 400)
    ax.plot(x, [cv.sod_exact(v) for v in x], color=INK, lw=1.2, label="exact", zorder=3)
    for k, (label, dump) in enumerate(runs):
        cells = dump["cells"]
        xc, rho = np.array(cells["centroid_x"]), np.array(cells["density"])
        inside = (xc > WINDOW[0]) & (xc < WINDOW[1])
        ax.plot(xc[inside], rho[inside], "o", ms=4, mfc=SERIES[k], mec="white", mew=0.4,
                label=label, zorder=2)
        plateau = (xc > 0.70) & (xc < 0.84)
        peak = np.argmax(np.where(plateau, rho, -np.inf))
        print(f"{label}: L1 {cv.l1_density_error(dump, cv.sod_exact):.4e}, "
              f"{dump['steps']} steps, densest cell in [0.70, 0.84] {rho[peak]:.5f} "
              f"at x = {xc[peak]:.4f}")
    ax.set_xlim(*WINDOW)
    ax.set_ylim(*DENSITY_RANGE)
    ax.axvline(JUMP_MATERIAL, color=MUTED, lw=0.8, ls="--")
    ax.annotate("material from x = 0.6", (JUMP_MATERIAL, DENSITY_RANGE[0]), color=MUTED,
                fontsize=9, ha="right", va="bottom", xytext=(-4, 4), textcoords="offset points")
    ax.set_xlabel("x", color=MUTED)
    ax.set_ylabel("density", color=MUTED)
    ax.set_title("Sod at t = 0.2, x >= 0.6 refined once (2x jump at x = 0.6)", color=INK,
                 fontsize=11, loc="left")
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.tick_params(colors=MUTED)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, labelcolor=INK, loc="upper right")
    fig.tight_layout()
    fig.savefig(args.output, dpi=120)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
