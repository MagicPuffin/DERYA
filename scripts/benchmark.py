#!/usr/bin/env python3
"""v0.3.5 benchmark: CPU time, peak memory and bit-identity of a fixed deck set.

Runs hydro_run on each deck of BENCHMARK (Sod 200 and Noh 200 at both
orders, Sedov 60, Kidder 20, Guderley 50 to t = 0.6 and Taylor-Green 80 at
order 2; order 2 with the SP-V limiter, except Taylor-Green, unlimited as
its deck), --repeat times each, serially, and prints one line per deck: the
best CPU time (user + system, from the child's own rusage) and the best
wall time, the speedup in wall time against the reference (the v0.3.5
gate's clock, Task 26; CPU time grows with threads), the peak RSS, and
whether every dump (the
final one and Guderley's intermediate ones) has the SHA-256 recorded in
the producer's reference (below). The dumps are JSON written with
round-trip doubles (nlohmann::json), so equal hashes mean bit-identical
states. The repeats must give the same hashes too: a run that does not is
reported as nondeterministic. Exits 1 if any dump differs from the
reference or any run fails.

--threads N runs hydro_run with OMP_NUM_THREADS=N (Task 29), printed in the
header; without it the environment's OMP_NUM_THREADS, if any, is left as it
is. A build without OpenMP ignores it.

--ranks N runs hydro_run under mpiexec on N ranks (--mpiexec, default
"mpiexec", with --oversubscribe: Open MPI counts this machine's 2 cores as
its slots), the forest and blocks producers (the structured mesh runs on one
rank), against the same reference: the v0.4 gate's item 7, MPI ranks
bit-identical to one rank (Task 40). The build must have MPI (build-mpi/, the "mpi"
preset); CPU time is then the ranks' together, RSS the largest rank's.

--producer picks the mesh producer of every deck (decisions.md,
"Ordering", rule 4): "structured" (the default), the hand-rolled mesh,
checked against Task 26's hashes, tests/reference_dumps/hashes.json; or
"forest", the uniform p4est forest, checked against
tests/reference_dumps/forest/hashes.json, without Guderley (its polar axis
stays on the structured mesh); or "blocks", the multi-block decks (a
forest of blocks, decks/spherical/sedov_eighth_<n>.json: Sedov on the
eighth sphere at 20 x 64, both orders, and 40 x 128 at order 2), each on
its own layout, checked against tests/reference_dumps/blocks/hashes.json
(decisions.md, "v0.5 setups").

--write-reference records the hashes and timings, once: the structured
reference from the build before any v0.3.5 change (Task 26; the order-2
SP-V decks' hashes, not their timings, from Task 49d, as the other two
producers'), the forest's
when the uniform forest was done (Task 34), the blocks' when the eighth
sphere's mesh was done (Task 48); it refuses to overwrite the file
without --force. The timings are this machine's (an i7-7500U, 2 cores), so
the speedups mean something only here. Run on demand, not from ctest: ~9
min per repeat on this machine (Sedov 60 ~4 min, Taylor-Green 80 ~3 min);
the blocks' ~7 min (the eighth sphere's 40 x 128 at order 2, 397 s).

Usage:
  python3 scripts/benchmark.py [--decks sod_200_o1 ...] [--repeat 3]
      [--producer structured|forest|blocks] [--threads N] [--hydro-run build/src/app/hydro_run] [--workdir DIR]
      [--ranks N [--mpiexec mpiexec]] [--write-reference [--force]]
"""
import argparse
import hashlib
import json
import os
import pathlib
import platform
import subprocess
import sys
import tempfile
import time

REPO = pathlib.Path(__file__).parent.parent
DECKS = REPO / "decks"
REFERENCE = {
    "structured": REPO / "tests" / "reference_dumps" / "hashes.json",
    "forest": REPO / "tests" / "reference_dumps" / "forest" / "hashes.json",
    "blocks": REPO / "tests" / "reference_dumps" / "blocks" / "hashes.json",
}

# name -> (deck, order, t_end or None for the deck's own).
BENCHMARK = {
    "sod_200_o1": ("convergence/sod_200.json", 1, None),
    "sod_200_o2": ("convergence/sod_200.json", 2, None),
    "noh_200_o1": ("convergence/noh_200.json", 1, None),
    "noh_200_o2": ("convergence/noh_200.json", 2, None),
    "sedov_60_o2": ("convergence/sedov_60.json", 2, None),
    "kidder_20_o2": ("convergence/kidder_20.json", 2, None),
    "guderley_50_o2": ("convergence/guderley_50.json", 2, 0.6),
    "taylor_green_80_o2": ("taylor_green.json", 2, None),
    "sedov_eighth_20_o1": ("spherical/sedov_eighth_20.json", 1, None),
    "sedov_eighth_20_o2": ("spherical/sedov_eighth_20.json", 2, None),
    "sedov_eighth_40_o2": ("spherical/sedov_eighth_40.json", 2, None),
}
# The multi-block decks, on their own layouts.
BLOCKS = [name for name in BENCHMARK if name.startswith("sedov_eighth")]
# The decks the structured mesh and the forest run: the others; on the
# forest, all but Guderley's.
STRUCTURED = [name for name in BENCHMARK if name not in BLOCKS]
FOREST = [name for name in STRUCTURED if not name.startswith("guderley")]
DECKS_OF = {"structured": STRUCTURED, "forest": FOREST, "blocks": BLOCKS}


def prepare(name, work, producer):
    """Write the deck for this benchmark into work, on the producer's mesh;
    returns (deck path, {dump label: path}). Input files by absolute path,
    all dumps into work."""
    deck_file, order, t_end = BENCHMARK[name]
    deck = json.loads((DECKS / deck_file).read_text())
    if producer != "blocks":
        deck["mesh"]["producer"] = producer
    if name.startswith("taylor_green"):
        deck["mesh"]["cells"] = [80, 80, 1]
    deck.setdefault("scheme", {})["order"] = order
    if order == 2 and "limiter" not in deck["scheme"]:
        deck["scheme"]["limiter"] = "sp-v"
    if t_end is not None:
        deck["time"]["t_end"] = t_end
    initial = deck["initial"]
    if "radial_profile" in initial:
        base = (DECKS / deck_file).parent
        initial["radial_profile"] = str((base / initial["radial_profile"]).resolve())
    output = deck.setdefault("output", {})
    output["log_every"] = 0
    dumps = {"final": work / f"{name}_dump.json"}
    kept = []
    for d in output.get("dumps", []):
        if d["t"] < deck["time"]["t_end"]:
            d["path"] = str(work / f"{name}_t{d['t']}_dump.json")
            dumps[f"t{d['t']}"] = pathlib.Path(d["path"])
            kept.append(d)
    if "dumps" in output:
        output["dumps"] = kept
    output["path"] = str(dumps["final"])
    deck_path = work / f"{name}.json"
    deck_path.write_text(json.dumps(deck, indent=2))
    return deck_path, dumps


def run(hydro_run, deck_path, dumps, env, launcher=()):
    """One run (under launcher, an mpiexec command, if given): (CPU seconds,
    wall seconds, peak RSS in MB, {label: sha256}, steps), or raises with the
    run's output."""
    for path in dumps.values():
        path.unlink(missing_ok=True)
    start = time.perf_counter()
    proc = subprocess.Popen([*launcher, str(hydro_run), str(deck_path), str(dumps["final"])],
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                            env=env)
    stderr = proc.stderr.read()
    _, status, usage = os.wait4(proc.pid, 0)
    wall = time.perf_counter() - start
    proc.returncode = os.waitstatus_to_exitcode(status)
    if proc.returncode != 0:
        raise RuntimeError(f"{deck_path.name}: exit {proc.returncode}: {stderr.strip()}")
    hashes = {label: hashlib.sha256(path.read_bytes()).hexdigest()
              for label, path in dumps.items()}
    steps = json.loads(dumps["final"].read_text())["steps"]
    return usage.ru_utime + usage.ru_stime, wall, usage.ru_maxrss / 1024.0, hashes, steps


def build_id():
    """The commit the build is assumed to be from, '-dirty' if src/ differs."""
    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO,
                          capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "src", "CMakeLists.txt"],
                           cwd=REPO).returncode != 0
    return head + ("-dirty" if dirty else "")


def cpu_model():
    try:
        for line in pathlib.Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--decks", nargs="+", choices=list(BENCHMARK),
                        help="default: every deck of the producer")
    parser.add_argument("--producer", choices=list(REFERENCE), default="structured")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--threads", type=int,
                        help="OMP_NUM_THREADS for hydro_run (default: the environment's)")
    parser.add_argument("--hydro-run", default=str(REPO / "build" / "src" / "app" / "hydro_run"))
    parser.add_argument("--workdir", help="keep the decks and dumps here (default: a temporary dir)")
    parser.add_argument("--ranks", type=int,
                        help="run under mpiexec on this many ranks (forest, blocks)")
    parser.add_argument("--mpiexec", default="mpiexec", help="with --ranks (default: mpiexec)")
    parser.add_argument("--write-reference", action="store_true",
                        help="record the hashes and timings in the producer's reference")
    parser.add_argument("--force", action="store_true",
                        help="with --write-reference, overwrite an existing reference")
    args = parser.parse_args()
    decks = DECKS_OF[args.producer]
    if args.decks is None:
        args.decks = decks
    elif not set(args.decks) <= set(decks):
        sys.exit(f"--producer {args.producer} runs only {' '.join(decks)}")
    launcher = ()
    if args.ranks is not None:
        if args.ranks < 1:
            sys.exit("--ranks must be at least 1")
        if args.producer == "structured":
            sys.exit("--ranks runs the forest and blocks producers (the structured mesh runs "
                     "on one rank)")
        if args.write_reference:
            sys.exit("--write-reference is written from one process, not under --ranks")
        launcher = (args.mpiexec, "-np", str(args.ranks), "--oversubscribe")
    reference_path = REFERENCE[args.producer]
    if args.write_reference and reference_path.exists() and not args.force:
        sys.exit(f"{reference_path} exists: it is written once and kept; --force to replace it")
    reference = (json.loads(reference_path.read_text()) if reference_path.exists()
                 else {"decks": {}})
    env = dict(os.environ)
    if args.threads is not None:
        if args.threads < 1:
            sys.exit("--threads must be at least 1")
        env["OMP_NUM_THREADS"] = str(args.threads)

    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(args.workdir or tmp).resolve()
        work.mkdir(parents=True, exist_ok=True)
        ranks = f", {args.ranks} ranks" if args.ranks is not None else ""
        print(f"hydro_run: {args.hydro_run}, producer {args.producer}{ranks}, OMP_NUM_THREADS="
              f"{env.get('OMP_NUM_THREADS', '(unset)')}", flush=True)
        print(f"{'deck':<20} {'steps':>6} {'cpu s':>9} {'wall s':>9} {'ref s':>9} {'speedup':>8} "
              f"{'RSS MB':>8}  dumps", flush=True)
        results, ok = {}, True
        for name in args.decks:
            deck_path, dumps = prepare(name, work, args.producer)
            try:
                runs = [run(args.hydro_run, deck_path, dumps, env, launcher)
                        for _ in range(args.repeat)]
            except RuntimeError as err:
                print(f"{name:<20} FAILED: {err}", flush=True)
                ok = False
                continue
            cpu = min(r[0] for r in runs)
            wall = min(r[1] for r in runs)
            rss = max(r[2] for r in runs)
            hashes, steps = runs[0][3], runs[0][4]
            ref = reference["decks"].get(name)
            if any(r[3] != hashes for r in runs):
                verdict = "NONDETERMINISTIC"
                ok = False
            elif ref is None:
                verdict = "no reference"
            elif ref["dumps"] == hashes:
                verdict = "identical"
            else:
                differ = sorted(k for k in set(ref["dumps"]) | set(hashes)
                                if ref["dumps"].get(k) != hashes.get(k))
                verdict = "DIFFER: " + " ".join(differ)
                ok = False
            ref_wall = ref["wall_s"] if ref else None
            speedup = f"{ref_wall / wall:8.2f}" if ref_wall else f"{'-':>8}"
            ref_text = f"{ref_wall:9.2f}" if ref_wall else f"{'-':>9}"
            print(f"{name:<20} {steps:>6} {cpu:9.2f} {wall:9.2f} {ref_text} {speedup} {rss:8.1f}"
                  f"  {verdict}", flush=True)
            results[name] = {"dumps": hashes, "steps": steps, "cpu_s": round(cpu, 3),
                             "wall_s": round(wall, 3), "peak_rss_mb": round(rss, 1)}

    if args.write_reference:
        if not ok or len(results) != len(decks):
            sys.exit("not written: every deck must run, deterministically")
        reference_path.parent.mkdir(parents=True, exist_ok=True)
        reference_path.write_text(json.dumps({
            "build": build_id(),
            "machine": cpu_model(),
            "repeat": args.repeat,
            "decks": results,
        }, indent=2) + "\n")
        print(f"wrote {reference_path.relative_to(REPO)}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
