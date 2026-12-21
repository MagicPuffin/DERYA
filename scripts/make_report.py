#!/usr/bin/env python3
"""Every V&V table and figure in one command (roadmap.md, DoD item 6).

Runs the convergence families and the Taylor-Green vortex at both orders,
then writes the tables to OUT/report.md and the figures to FIGURES:
- v0.2: Sod, Noh, Saltzman at 50/100/200 (convergence.py): the L1 table and
  rates, the v0.2 gate, convergence_v0.2.png, and the profiles at 200,
  profiles_{sod,noh,saltzman}_200.png (plot_comparison.py);
- Taylor-Green, order 2 unlimited at 10/20/40, next to Georges' thesis's
  Table 3.1(b) (taylor_green_convergence.py), and the mesh and profiles at
  the finest size, both orders, profiles_taylor_green_<n>.png
  (plot_taylor_green.py, which runs that size again on the structured
  mesh, whose numbering its mesh panel reads; Task 34);
- v0.3: Kidder at 10/20/40 and its figure at 10 (plot_kidder.py); with
  --expensive also LeBlanc (uniform and with the refined layer) at
  225/450/900, Sedov at 30/60/120 and Guderley at 50/100 (and 200 to t =
  0.6), the v0.3 gate, convergence_v0.3.png and the profiles at the finest
  meshes (LeBlanc 900, Sedov 120, Guderley 100: plot_comparison.py,
  plot_guderley.py), and Taylor-Green at 80 and 160 too.

--expensive costs ~1.3 h on 2 cores (--jobs 4, 4.3 h of CPU; Task 30): the
order-2 runs of Guderley 100 and Sedov 120 are the longest. Each run gets
one OpenMP thread (OMP_NUM_THREADS=1 unless set): the jobs already fill the
cores, and 4 jobs x 4 spinning threads would run several times slower
(Task 29). Without --expensive, ~20 min before v0.3.5. The decks
and dumps stay in OUT/dumps, and a run whose deck there is unchanged is read
instead of run again (--fresh runs everything), so the expensive runs are
paid once per build: rebuild hydro_run and use --fresh after a code change.
Run on demand, not from ctest.

Usage:
  python3 scripts/make_report.py [--expensive] [--fresh] [--jobs 4]
      [--out build/report] [--figures docs/figures]
      [--hydro-run build/src/app/hydro_run]
"""
import argparse
import concurrent.futures
import datetime
import json
import os
import pathlib
import subprocess
import sys

import convergence as cv
import taylor_green_convergence as tgc

REPO = pathlib.Path(__file__).parent.parent
SCRIPTS = REPO / "scripts"
V02 = ["sod", "noh", "saltzman"]
V03_CHEAP, V03_EXPENSIVE = ["kidder"], ["leblanc", "leblanc_layer", "sedov", "guderley"]
TG_CHEAP, TG_EXPENSIVE = [10, 20, 40], [80, 160]
TG_DECK = REPO / "decks" / "taylor_green.json"


def run_everything(hydro_run, problems, tg_sizes, work, jobs, reuse):
    """Every convergence run and Taylor-Green run, in one pool, costliest
    first: ({(problem, n, order): result}, {(n, order): dump})."""
    tg_base = json.loads(TG_DECK.read_text())
    tg_finest = tg_sizes[-1]
    tasks = [("cv", (p, n, o)) for p in problems for n in cv.SIZES.get(p, [50, 100, 200])
             for o in (1, 2)]
    # Order 2 unlimited at every size (the table), order 1 at the finest (the figure).
    tasks += [("tg", (n, 2)) for n in tg_sizes] + [("tg", (tg_finest, 1))]

    def cost(task):
        kind, key = task
        return cv.cost(*key) if kind == "cv" else key[0] ** 3 * key[1]

    def run(task):
        kind, key = task
        if kind == "cv":
            return cv.run_one(hydro_run, *key, work, "sp-v", reuse)
        n, order = key
        return tgc.run_one(hydro_run, tg_base, n, order, "none", work, reuse)[0]

    results, tg = {}, {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(run, t): t for t in sorted(tasks, key=cost, reverse=True)}
        for future in concurrent.futures.as_completed(futures):
            kind, key = futures[future]
            (results if kind == "cv" else tg)[key] = future.result()
            print(f"  done: {kind} {key}", flush=True)
    return results, tg


def tg_table(tg, sizes):
    base = json.loads(TG_DECK.read_text())
    lines = ["| Mesh | steps | E_L1 | O_L1 | E_L2 | O_L2 | E_Linf | O_Linf | thesis E_L1 | "
             "thesis E_L2 | thesis E_Linf |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n, steps, e, rates in tgc.rows({n: tg[(n, 2)] for n in sizes}, tgc.constants(base)):
        cols = " | ".join(f"{err:.3e} | {'' if r is None else f'{r:.2f}'}"
                          for err, r in zip(e, rates))
        ref = (" | ".join(f"{x:.2e}" for x in tgc.THESIS[n]) if n in tgc.THESIS
               else "- | - | -")
        lines.append(f"| {n}x{n} | {steps} | {cols} | {ref} |")
    return lines


def details(results, problems, sizes):
    """The v0.3 gate's per-problem measures, each run's: Markdown rows."""
    lines = ["| Problem | n | Order 1 | Order 2 |", "|---|---|---|---|"]
    for problem in problems:
        for n in sizes[problem]:
            cols = []
            for o in (1, 2):
                r = results[(problem, n, o)]
                if "error" in r:
                    cols.append("FAILED: " + r["error"].splitlines()[-1][:60])
                    continue
                if problem.startswith("leblanc"):
                    text = f"shock {r['shock']:.3f}"
                elif problem == "sedov":
                    text = (f"shock {r['shock']:.3f}, peak rho {r['peak']:.2f}, "
                            f"spread {r['spread']:.2f}")
                elif problem == "kidder":
                    text = (f"radii {r['radii'][0]:.5f}, {r['radii'][1]:.5f}; "
                            f"entropy {r['entropy']:.4f}")
                elif problem == "guderley":
                    text = f"shock at 0.6 {r['shock']:.4f}, trajectory {r['trajectory']:.4f}"
                    if "spread" in r:
                        text += f"; at 0.9 peak rho {r['peak']:.1f}, ring spread {r['spread']:.2g}"
                    else:
                        text += "; to t = 0.6 only"
                else:
                    text = ""
                cols.append(f"{text}; {r['steps']} steps")
            lines.append(f"| {cv.NAMES[problem]} | {n} | {cols[0]} | {cols[1]} |")
    return lines


def plot(script, *args):
    """Run one of the plotting scripts; its output line, or the failure."""
    proc = subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)],
                          capture_output=True, text=True, cwd=SCRIPTS)
    if proc.returncode != 0:
        raise SystemExit(f"{script} failed:\n{proc.stderr}")
    print("  " + proc.stdout.strip().splitlines()[-1], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--expensive", action="store_true",
                        help="also LeBlanc, Sedov, Guderley and Taylor-Green 80, 160 (~1.3 h "
                             "on 2 cores)")
    parser.add_argument("--fresh", action="store_true",
                        help="run everything, even the runs whose dumps are in OUT/dumps")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--out", type=pathlib.Path, default=REPO / "build" / "report")
    parser.add_argument("--figures", type=pathlib.Path, default=REPO / "docs" / "figures")
    parser.add_argument("--hydro-run", type=pathlib.Path,
                        default=REPO / "build" / "src" / "app" / "hydro_run")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "1")  # the jobs fill the cores
    hydro_run = args.hydro_run.resolve()
    work = (args.out / "dumps").resolve()
    work.mkdir(parents=True, exist_ok=True)
    figures = args.figures.resolve()
    figures.mkdir(parents=True, exist_ok=True)

    v03 = V03_CHEAP + (V03_EXPENSIVE if args.expensive else [])
    v03 = [p for p in cv.EXACT if p in v03]  # convergence.py's order
    tg_sizes = TG_CHEAP + (TG_EXPENSIVE if args.expensive else [])
    print(f"running ({'expensive' if args.expensive else 'cheap'} set) in {work}", flush=True)
    results, tg = run_everything(hydro_run, V02 + v03, tg_sizes, work, args.jobs,
                                 not args.fresh)
    sizes = {p: cv.SIZES.get(p, [50, 100, 200]) for p in V02 + v03}

    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True, cwd=REPO).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True,
                           cwd=REPO).stdout.strip()
    report = ["# V&V report", "",
              f"`scripts/make_report.py{' --expensive' if args.expensive else ''}`, "
              f"{datetime.date.today()}, commit {commit}{' (uncommitted changes)' if dirty else ''}, "
              f"`{hydro_run}`. L1 density errors and observed rates; figures in "
              f"`{figures}`.", ""]
    all_ok = True
    for title, problems, figure in (
            ("v0.2: Sod, Noh, Saltzman", V02, "convergence_v0.2.png"),
            ("v0.3: " + ", ".join(cv.NAMES[p] for p in v03), v03,
             "convergence_v0.3.png" if args.expensive else None)):
        ok, notes = cv.check_gate(results, problems, sizes, [1, 2])
        all_ok = all_ok and ok
        report += [f"## {title}", ""] + cv.table(results, problems, sizes, [1, 2], True) + [""]
        if problems is v03:
            report += ["Per-run measures (the v0.3 gate's, `roadmap.md`):", ""]
            report += details(results, problems, sizes) + [""]
        partial = problems is v03 and not args.expensive
        report.append(f"Gate{' (Kidder only; the rest needs --expensive)' if partial else ''}: "
                      f"**{'PASS' if ok else 'FAIL'}**")
        report += [f"- {note}" for note in notes] + [""]
        if figure:
            cv.plot(results, problems, sizes, [1, 2], figures / figure)
    report += [f"## Taylor-Green, order 2 unlimited (t = 0.5)", "",
               "Pressure errors (thesis Eq. 3.7) and orders, next to Georges' thesis's "
               "Table 3.1(b).", ""] + tg_table(tg, tg_sizes) + [""]
    (args.out / "report.md").write_text("\n".join(report))
    print(f"wrote {args.out / 'report.md'}", flush=True)

    oracles = REPO / "tests" / "oracle_data"
    orders = ["--labels", "order 1", "order 2 (SP-V)"]
    for p in V02:
        plot("plot_comparison.py", work / f"{p}_200_o1_dump.json", work / f"{p}_200_o2_dump.json",
             *orders, "--oracle", oracles / f"{p}.json", "-o", figures / f"profiles_{p}_200.png")
    plot("plot_taylor_green.py", "--size", tg_sizes[-1], "--dumps", work, "--hydro-run",
         hydro_run, "-o", figures / f"profiles_taylor_green_{tg_sizes[-1]}.png")
    plot("plot_kidder.py", "--size", 10, "--unlimited", "--hydro-run", hydro_run,
         "-o", figures / "profiles_kidder_10.png")
    if args.expensive:
        for p in ("leblanc", "leblanc_layer"):
            plot("plot_comparison.py", work / f"{p}_900_o1_dump.json",
                 work / f"{p}_900_o2_dump.json", *orders, "--oracle", oracles / "leblanc.json",
                 "--log", "density", "pressure", "-o", figures / f"profiles_{p}_900.png")
        plot("plot_comparison.py", work / "sedov_120_o1_dump.json",
             work / "sedov_120_o2_dump.json", *orders, "--oracle", oracles / "sedov.json",
             "--radial", "-o", figures / "profiles_sedov_120.png")
        plot("plot_guderley.py", "--size", 100, "--dumps", work, "-o",
             figures / "profiles_guderley_100.png")
    print("gates:", "PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
