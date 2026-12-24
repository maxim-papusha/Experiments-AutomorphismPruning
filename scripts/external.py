"""Reproduce the external symmetry estimates and timings in Table 4."""

import argparse
import csv
from datetime import datetime, timezone
from pathlib import Path
from unittest.mock import patch

from stereomolgraph.algorithms import symmetry

from molecules import EXTERNAL_PAIRED, MODELS, inputs
from rotors import measure_calls


def calculate(timed, models):
    for letter, key in MODELS.items():
        if letter not in models:
            continue
        graph, _, info = inputs(key)
        paired = letter in EXTERNAL_PAIRED
        row = dict(table_id=letter, example=key)
        if timed:
            times = measure_calls(symmetry.external_symmetry_number, graph, pruned_only=not paired)
            estimate = times.pop("answer")
            row.update(times)
        else:
            with patch.object(symmetry, "_last_bond_automorphism",
                              wraps=symmetry._last_bond_automorphism) as transfer:
                estimate = symmetry.external_symmetry_number(graph, prune_automorphisms=True)
            row["transfers"] = transfer.call_count
            if paired:
                assert symmetry.external_symmetry_number(graph) == estimate
        assert estimate > 0 and info["sigma"] % estimate == 0
        if key == "c60":
            assert estimate == 60
        row.update(sigma_ext=estimate, exhaustive=estimate if paired else "")
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true", help="time one warm-up and five measured calls")
    parser.add_argument("--models", default="".join(MODELS), help="Table 4 letters, e.g. ABQR")
    args = parser.parse_args()
    if not args.models or not set(args.models) <= MODELS.keys():
        parser.error("select one or more letters from A to W")

    folder = Path("results") / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    folder.mkdir(parents=True)
    output = folder / ("external.csv" if args.time else "estimates.csv")
    print(output, flush=True)
    rows = []
    for row in calculate(args.time, args.models):
        rows.append(row)
        details = (row.get("exhaustive_ms", "NT"), row["pruned_ms"], "ms") if args.time else (
            row["transfers"], "orientation transfers")
        print(row["table_id"], row["example"], row["sigma_ext"], *details, flush=True)
    with output.open("x", encoding="utf-8", newline="") as file:
        fields = dict.fromkeys(k for row in rows for k in row)
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
