"""Rebuild the manuscript data from the individual measurements (standard library)."""

import argparse
import csv
import json
import os
import shutil
import subprocess
from math import prod
from pathlib import Path
from statistics import median

import rotors
from molecules import EXTERNAL_PAIRED, METHODS, MODELS, PANELS

ROOT = Path(__file__).resolve().parents[1]
JOBS = ("warmup", "call1", "call2", "call3")
ARTICLE = dict(
    article="Automorphism pruning for efficient symmetry number calculations with StereoMolGraph",
    journal="Journal of Mathematical Chemistry",
    author=("Maxim Papusha [1,2], Andreas V. Copan [1,2], "
            "Brandon Rotavera [1,2] (corresponding author)"),
    affiliation=("[1] College of Engineering, University of Georgia, Athens, Georgia 30602, USA | "
                 "[2] Department of Chemistry, University of Georgia, Athens, Georgia 30602, USA"),
    corresponding_email="rotavera@uga.edu",
)


def summarize(letter, pair):
    first, second = pair
    fields = ("example", "carbons", "hydrogens", "smiles", "connectivity", "sigma", "method", "limit_s")
    row = {"table_id": letter, **{k: first[k] for k in fields}}
    assert all(row[k] == second[k] for k in fields)
    method, sigma = row["method"], row["sigma"]
    expected = [sigma, row["connectivity"]] if method == "post" else sigma
    schedule = JOBS + (("diagnostic",) if method == "prune" else ())
    times, diagnostics = [], []
    for record in pair:
        samples = record["samples"]
        stop = record.get("stopped_at", "")
        assert record["status"] == ("timeout" if stop else "complete")
        assert tuple(samples) == (schedule[:schedule.index(stop)] if stop else schedule)
        prefix = f'run{record["run"]}_'
        row[prefix + "status"] = record["status"]
        row[prefix + "stopped_at"] = stop
        for job in JOBS:
            sample = samples.get(job)
            row[prefix + job + "_ns"] = sample["search_ns"] if sample else ""
            if sample:
                assert sample["answer"] == expected and sample["search_ns"] > 0
                if job != "warmup":
                    times.append(sample["search_ns"])
        if "diagnostic" in samples:
            diagnostics.append(samples["diagnostic"])
    # A missing call never counts as a zero or as a measurement at the limit.
    row["returned_sigma"] = sigma if len(times) == 6 else ""
    row["median_ms"] = median(times) / 1e6 if len(times) == 6 else ""
    row.update(generators="", orbit_factors="", trials="")
    if diagnostics:
        d = diagnostics[0]
        assert all(item == d for item in diagnostics) and prod(d["factors"]) == sigma
        row.update(generators=d["generators"], trials=d["trials"],
                   orbit_factors=" * ".join(map(str, d["factors"])))
    return row


def plot_label(letter, sigma):
    if sigma < 10000 and letter != "S":
        return str(sigma)
    multiplier = 12 if letter in "OP" else 2 if letter in "TV" else 1
    exponent = 0
    while multiplier * 3**exponent < sigma:
        exponent += 1
    assert multiplier * 3**exponent == sigma
    prefix = "" if multiplier == 1 else rf"{multiplier}\cdot"
    return rf"${prefix}3^{{{exponent}}}$"


def report(path, folder):
    records = [json.loads(line) for line in path.read_text().splitlines()]
    names = {r["example"] for r in records}
    schedule = []
    for panel in PANELS:
        pairs = [(k, m) for k in panel if k in names for m in METHODS]
        schedule.extend((run, k, m) for run, seq in enumerate((pairs, pairs[::-1]), 1) for k, m in seq)
    assert [(r["run"], r["example"], r["method"]) for r in records] == schedule
    groups = {}
    for r in records:
        groups.setdefault((r["example"], r["method"]), []).append(r)

    points, rows = [], []
    print("ID Example       VF2++ ms   SA ms   SAP ms    SA/SAP    pass1    pass2")
    for letter, key in MODELS.items():
        if key not in names:
            continue
        post, stereo, prune = [summarize(letter, groups[key, m]) for m in METHODS]
        for field in ("smiles", "carbons", "hydrogens", "connectivity", "sigma", "limit_s"):
            assert post[field] == stereo[field] == prune[field], (letter, field)
        rows.extend((post, stereo, prune))
        times = [r["median_ms"] for r in (post, stereo, prune)]
        points.append((prune["sigma"], letter, times))
        ratios = []
        for passes in ((1, 2), (1,), (2,)):
            fields = [f"run{i}_call{j}_ns" for i in passes for j in (1, 2, 3)]
            s, p = ([row[k] for k in fields] for row in (stereo, prune))
            ratios.append(median(s) / median(p) if all(s + p) else "")
        print(letter, f"{key:11}", *(f"{v:9.3f}" if v else "        -" for v in times + ratios))

    for method in METHODS:
        completed = sum(bool(r["median_ms"]) for r in rows if r["method"] == method)
        print(f"{method}: {completed}/{len(names)} completed")

    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "benchmark.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=[*rows[0], *ARTICLE])
        writer.writeheader()
        writer.writerows(r | ARTICLE for r in rows)

    levels = sorted({sigma for sigma, _, _ in points})
    with (folder / "benchmark.dat").open("w", encoding="ascii") as file:
        print("position id sigma label post stereo prune", file=file)
        for sigma, letter, times in sorted(points):
            # Two pairs of molecules share the ticks at 81 and 243.
            position = levels.index(sigma)
            if letter in "CQDE":
                position += -0.255 if letter in "CD" else 0.255
            print(position, letter, sigma, plot_label(letter, sigma),
                  *(v or "nan" for v in times), file=file)
    print(sum(bool(r["median_ms"]) for r in rows), "complete molecular medians in", folder)
    return rows


def external_summary(rows):
    print("Table 4 external estimates: ID, estimate, SA ms, SAP ms")
    for r in rows:
        key = r["table_id"]
        assert MODELS[key] == r["example"]
        assert r["exhaustive"] == (r["sigma_ext"] if key in EXTERNAL_PAIRED else "")
        rotors.check_timings(r, pruned_only=key not in EXTERNAL_PAIRED)
        print(key, r["sigma_ext"], r.get("exhaustive_ms") or "NT", r["pruned_ms"])
    ratios = [float(r["speedup"]) for r in rows if r.get("speedup")]
    if ratios:
        print(f"External pruning faster in {sum(s > 1 for s in ratios)}/{len(ratios)}, median ratio {median(ratios):.4f}")


def latest(name):
    return max((ROOT / "results").glob(f"*Z/{name}"), default=None)


def read_csv(path):
    print(path)
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--molecular", type=Path, default=latest("molecular.jsonl"))
    parser.add_argument("--external", type=Path, default=latest("external.csv"))
    parser.add_argument("--rotors", type=Path, default=latest("rotors.csv"))
    parser.add_argument("--figure", action="store_true", help="build Figure 5 with pdfLaTeX")
    args = parser.parse_args()
    if not (args.molecular or args.external or args.rotors):
        parser.error("run benchmark, external --time or rotors first")
    if args.molecular:
        print(args.molecular)
        molecular = report(args.molecular, args.molecular.parent)
    if args.figure:
        if not args.molecular or len(molecular) != len(MODELS) * len(METHODS):
            parser.error("Figure 5 requires a full molecular run. Run benchmark without --models.")
        pdflatex = shutil.which("pdflatex") or (
            Path(os.getenv("LOCALAPPDATA", ".")) / "Programs/MiKTeX/miktex/bin/x64/pdflatex.exe"
        )
        if not Path(pdflatex).is_file():
            parser.error("Figure 5 requires pdfLaTeX with PGFPlots 1.18 on PATH.")
        subprocess.run([pdflatex, "-interaction=nonstopmode", "-halt-on-error",
                        Path(__file__).with_name("figure5.tex").resolve()],
                       cwd=args.molecular.parent, check=True)
    if args.external:
        external = read_csv(args.external)
        external_summary(external)
    if args.rotors:
        controls = read_csv(args.rotors)
        rotors.summary(controls)
        if args.external:
            estimates = {r["table_id"]: r["sigma_ext"] for r in external}
            for r in controls:
                if r["model"] in estimates and r["api"] == "external_symmetry_number":
                    assert estimates[r["model"]] == r["answer"]
