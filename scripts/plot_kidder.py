#!/usr/bin/env python3
"""Kidder's shell: the density scatter at tau_1 and the radii against time.

Runs hydro_run on decks/convergence/kidder_<n>.json at each order (order 2
with SP-V, and optionally unlimited), probing the nodes on the inner and
outer surfaces on the plane theta = 0, and draws two panels, as the thesis's
Figs. 3.17c-d and 3.19c-d: every cell's density against its centroid
radius at tau_1 over the exact profile h^-2 rho0(r / h), and the inner and
outer radii against t over h(t) 0.9 and h(t). Run on demand, not from
ctest.

Usage:
  python3 scripts/plot_kidder.py [--size 10] [--unlimited]
      [--hydro-run build/src/app/hydro_run] [-o docs/figures/profiles_kidder_10.png]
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


def run(hydro_run, n, scheme, work):
    """The dump and the probed (t, inner radius, outer radius) of one run."""
    deck = json.loads((cv.DECKS / f"kidder_{n}.json").read_text())
    deck["scheme"] = scheme
    # The probes below name the structured mesh's nodes; the forest's states
    # match it to round-off (decisions.md, "Ordering").
    deck["mesh"]["producer"] = "structured"
    tag = "_".join(f"{k}{v}" for k, v in scheme.items())
    deck_path, dump_path = work / f"kidder_{tag}.json", work / f"kidder_{tag}_dump.json"
    probe_path = work / f"kidder_{tag}_probes.jsonl"
    deck_path.write_text(json.dumps(deck))
    # Node i + (n + 1) j on level 0: i = 0 inner, i = n outer, j = 0 (theta = 0).
    subprocess.run([str(hydro_run), str(deck_path), str(dump_path), "--probe-node", "0",
                    "--probe-node", str(n), "--probe-out", str(probe_path)],
                   check=True, capture_output=True)
    t, inner, outer = [], [], []
    for line in probe_path.read_text().splitlines():
        p = json.loads(line)
        r = float(np.hypot(*p["position"][:2]))
        if p["node"] == 0:
            t.append(p["t"])
            inner.append(r)
        else:
            outer.append(r)
    return json.loads(dump_path.read_text()), (t, inner, outer)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--size", type=int, default=10, help="cells in r (n x 4n)")
    parser.add_argument("--unlimited", action="store_true",
                        help="also order 2 with no limiter")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    parser.add_argument("-o", "--output", type=pathlib.Path, default=None)
    args = parser.parse_args()
    output = args.output or REPO / "docs" / "figures" / f"profiles_kidder_{args.size}.png"

    schemes = [("order 1", {"order": 1}), ("order 2, SP-V", {"order": 2})]
    if args.unlimited:
        schemes.append(("order 2, unlimited", {"order": 2, "limiter": "none"}))
    with tempfile.TemporaryDirectory() as tmp:
        runs = [(label, *run(args.hydro_run, args.size, s, pathlib.Path(tmp)))
                for label, s in schemes]

    fig, (ax_rho, ax_r) = plt.subplots(1, 2, figsize=(11, 4.2))
    h = cv.kidder_h(cv.KIDDER_TAU1)
    r = np.linspace(h * cv.KIDDER_R[0], h * cv.KIDDER_R[1], 200)
    ax_rho.plot(r, [cv.kidder_exact(x) for x in r], color=INK, lw=1.2, label="exact", zorder=3)
    t = np.linspace(0.0, cv.KIDDER_TAU1, 200)
    hs = np.array([cv.kidder_h(x) for x in t])
    for b, name in zip(cv.KIDDER_R, ("inner", "outer")):
        ax_r.plot(t, hs * b, color=INK, lw=1.2, label="exact" if b == 1.0 else None, zorder=3)
    for k, (label, dump, (tp, inner, outer)) in enumerate(runs):
        cells = dump["cells"]
        ax_rho.plot(np.hypot(cells["centroid_x"], cells["centroid_y"]), cells["density"], "o",
                    ms=4, mfc=SERIES[k], mec="white", mew=0.4, label=label, zorder=2)
        every = max(1, len(tp) // 25)
        for radii in (inner, outer):
            ax_r.plot(tp[::every], radii[::every], "o", ms=4, mfc=SERIES[k], mec="white",
                      mew=0.4, label=label if radii is inner else None, zorder=2)
    ax_rho.set_xlabel("r", color=MUTED)
    ax_rho.set_ylabel("density", color=MUTED)
    ax_rho.set_title(f"Density at tau_1 = {cv.KIDDER_TAU1:.6f}", color=INK, fontsize=11,
                     loc="left")
    ax_r.set_xlabel("t", color=MUTED)
    ax_r.set_ylabel("radius (theta = 0)", color=MUTED)
    ax_r.set_title("Inner and outer radii", color=INK, fontsize=11, loc="left")
    for ax in (ax_rho, ax_r):
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.tick_params(colors=MUTED)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(frameon=False, labelcolor=INK)
    n = args.size
    fig.suptitle(f"Kidder's shell, {n} x {4 * n} cells", color=INK)
    fig.tight_layout()
    fig.savefig(output, dpi=120)
    print(f"wrote {output}")


if __name__ == "__main__":
    main()
