"""Time VF2++, SA-VF2++ and SAP-VF2++ for the models in Table 4."""

import argparse
import json
import math
import multiprocessing as mp
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter_ns
from unittest.mock import patch

from stereomolgraph.algorithms import isomorphism as iso
from stereomolgraph.algorithms._automorphism import stabilizer_orbit
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.algorithms.symmetry import symmetry_number
from stereomolgraph.stereodescriptors import Tetrahedral

from molecules import METHODS, MODELS, PANELS, inputs


def postfilter(graph, colors):
    """Each complete connectivity mapping is checked until its first mismatch."""
    sites = graph.stereo
    count = 0
    visited = 0
    for p in vf2pp_all_isomorphisms(
        graph, graph, atom_labels=(colors, colors), stereo=False
    ):
        visited += 1
        for atom, d in sites.items():
            if Tetrahedral(tuple(p[i] if i is not None else None for i in d.atoms), d.parity) != sites[p[atom]]:
                break
        else:
            count += 1
    return count, visited


def diagnostic(graph, labels):
    """Untimed. Record trial counts, atom order, generators and orbit factors."""
    original = iso._graph_feasibility
    count, order = 0, []

    def counted(*args):
        nonlocal count
        count += 1
        if count <= len(graph):
            assert args[0] == args[1]
            order.append(args[0])
        return original(*args)

    with patch.object(iso, "_graph_feasibility", counted):
        generators = list(iso._automorphism_generators(graph, atom_labels=labels))
    remaining, factors = generators, []
    for atom in order:
        if any(p[atom] != atom for p in remaining):
            factors.append(len(stabilizer_orbit([atom], remaining)))
            remaining = [p for p in remaining if p[atom] == atom]
    stats = dict(generators=len(generators), factors=factors, trials=count, order=order)
    return stats, generators


def worker(pipe, key, method):
    mol, labels, info = inputs(key)
    pipe.send("ready")
    while True:
        job = pipe.recv()
        if job == "stop":
            return
        if job == "diagnostic":
            stats, _ = diagnostic(mol, labels)
            assert math.prod(stats["factors"]) == info["sigma"]
            pipe.send(stats)
            continue
        start = perf_counter_ns()
        if method == "post":
            answer = postfilter(mol, labels)
        else:
            answer = symmetry_number(mol, atom_labels=labels, prune_automorphisms=(method == "prune"))
        elapsed = perf_counter_ns() - start
        expected = (info["sigma"], info["connectivity"]) if method == "post" else info["sigma"]
        if answer != expected or list(labels) != list(mol.atom_types):
            raise ArithmeticError((key, method, answer, expected))
        pipe.send(dict(search_ns=elapsed, answer=answer))


def block(key, method, seconds):
    """Bound each call with a supervisor. Keep startup and IPC out of search_ns."""
    ctx = mp.get_context("spawn")
    pipe, child = ctx.Pipe()
    proc = ctx.Process(target=worker, args=(child, key, method))
    proc.start()
    child.close()
    samples = {}
    try:
        if not pipe.poll(60) or pipe.recv() != "ready":
            raise RuntimeError("Worker startup failed")
        jobs = ["warmup", "call1", "call2", "call3"]
        if method == "prune":
            jobs.append("diagnostic")
        for job in jobs:
            pipe.send(job)
            if not pipe.poll(seconds):
                return dict(status="timeout", stopped_at=job, samples=samples)
            samples[job] = pipe.recv()
        pipe.send("stop")
        return dict(status="complete", samples=samples)
    finally:
        if proc.is_alive():
            proc.terminate()
        proc.join(3)
        if proc.is_alive():
            proc.kill()
            proc.join()
        pipe.close()
        proc.close()


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", default="".join(MODELS), help="Table 4 letters, e.g. ABQR")
    parser.add_argument("--seconds", type=float, default=600, help="limit per call")
    args = parser.parse_args()
    if not args.models or not set(args.models) <= MODELS.keys():
        parser.error("select one or more letters from A to W")
    if not math.isfinite(args.seconds) or args.seconds <= 0:
        parser.error("--seconds must be positive and finite")

    selected = {MODELS[i] for i in args.models}
    folder = Path("results") / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    folder.mkdir(parents=True)
    path = folder / "molecular.jsonl"
    print(path, flush=True)
    with path.open("x", encoding="utf-8") as log:
        for panel in PANELS:
            pairs = [(k, m) for k in panel if k in selected for m in METHODS]
            for run, sequence in enumerate((pairs, pairs[::-1]), 1):
                for key, method in sequence:
                    _, _, data = inputs(key)
                    record = block(key, method, args.seconds)
                    row = dict(run=run, **data, method=method, limit_s=args.seconds, **record)
                    log.write(json.dumps(row) + "\n")
                    log.flush()
                    print(run, key, method, row["status"], row.get("stopped_at", ""), flush=True)

    from report import report
    report(path, folder)


if __name__ == "__main__":
    main()
