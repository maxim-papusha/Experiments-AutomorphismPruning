"""Check bond and external symmetry numbers and reproduce Table 5.

SI structures are from Papusha and Copan, version 3,
https://doi.org/10.5281/zenodo.21100102. Bond indices start at zero.
"""

import argparse
import csv
import faulthandler
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from statistics import median
from time import perf_counter_ns

INPUTS = Path(__file__).with_name("rotor_inputs.csv")
# The two factors are the predicted endpoint stabilizer order and bond count.
CONTROLS = {
    "A": (9, 3), "X1": (3**26, 3), "X2": (3**80, 3),
    "Y1": (3**14, 3), "Y2": (3**12, 1), "Y3": (3**41, 3),
    "Y4": (3**53, 3), "Y5": (3**8, 1), "Y6": (3**17, 1),
    "Z1": (4, 2), "Z2": (2*3**4, 6),
    # Each phenyl contributes 2, each tert-butyl 3**4, and the methyl in Z3 adds 3.
    "Z3": (2*3**5, 3), "Z4": (4*3**4, 1), "Z5": (4*3**8, 1),
}
PRUNED_ONLY = {key for key, (order, _) in CONTROLS.items() if order > 3**8}
MODES = {"exhaustive": {}, "pruned": {"prune_automorphisms": True}}


def check_timings(row, *, pruned_only):
    for mode in MODES:
        samples = [row.get(f"{mode}_{i}_ns") for i in range(1, 6)]
        if mode == "exhaustive" and pruned_only:
            assert not any(samples + [row.get("exhaustive_ms"), row.get("speedup")])
            continue
        ns = list(map(int, samples))
        assert min(ns) > 0 and median(ns) / 1e6 == float(row[mode + "_ms"])
    if row.get("exhaustive_ms"):
        ratio = float(row["exhaustive_ms"]) / float(row["pruned_ms"])
        assert abs(ratio / float(row["speedup"]) - 1) < 1e-12


def summary(rows):
    controls = [r for r in rows if r["group"] == "control"]
    # Accept earlier control series when reading archived reports.
    ids = [r["model"] for r in controls]
    base = list(CONTROLS)[:-3]
    cages = list("AWX") + list(CONTROLS)[3:]
    archived = base + [f"Ch{i}" for i in range(1, 5)]
    assert ids in (list(CONTROLS), base, cages, archived, list("AWX"), list("AANNOOPP"))
    assert len(rows) == 35 + len(controls)
    omitted = PRUNED_ONLY | {"O", "P", "W", "X"}
    if ids == cages:  # The archived Z5 was a different molecule.
        omitted = omitted - {"Z5"}
    for row in rows:
        check_timings(row, pruned_only=row["model"] in omitted)

    for kind, count in (("bond", 15), ("external", 19)):
        cases = [r for r in rows if r["group"] == "SI" and r["api"] == kind + "_symmetry_number"]
        assert len(cases) == count
        ts = sum(r["name"].startswith("ts-") for r in cases)
        assert ts == (9 if kind == "external" else 0)
        e, p = [sum(float(r[m + "_ms"]) for r in cases) for m in MODES]
        ratios = [float(r["speedup"]) for r in cases]
        print(f"{kind}: {count} cases ({ts} TS), pruning faster in {sum(s > 1 for s in ratios)}")
        print(f"  sums {e:.4f} / {p:.4f} ms = {e/p:.4f}, median ratio {median(ratios):.4f}")
    print("Controls: model, calculation, stabilizer order, answer, exhaustive ms, pruned ms")
    for r in controls:
        if ids in (list(CONTROLS), base):
            assert (int(r["stabilizer"]), int(r["answer"])) == CONTROLS[r["model"]]
        print(r["model"], r["api"], r.get("stabilizer", "—"), r["answer"],
              r.get("exhaustive_ms") or "—", r["pruned_ms"])


def molecule(row):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from stereomolgraph import StereoMolGraph
    from stereomolgraph.stereodescriptors import AtropBond

    name, smiles = row["name"], row["smiles"]
    if name == "p-cresol":
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        mol.UpdatePropertyCache(strict=True)
        mol = Chem.AddHs(mol)
        Chem.SanitizeMol(mol)
    else:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if row.get("model") in ("Z3", "Z4", "Z5"):
        from rdkit.Chem import rdCIPLabeler

        rdCIPLabeler.AssignCIPLabels(mol)
        centers = {a.GetIdx(): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}
        assert centers == ({0: "S", 1: "S"} if row["model"] == "Z5" else {1: "S"})
    if name.startswith("bond-"):
        rdDepictor.Compute2DCoords(mol)
        fixed = name == "bond-13"
        graph = StereoMolGraph.from_rdmol(
            mol, stereo_complete=True, resonance=not fixed, lone_pair_stereo=not fixed
        )
        if fixed:
            graph.set_bond_stereo(AtropBond((3, 13, 4, 5, 6, 11), 1))
        return graph
    return StereoMolGraph.from_rdmol(mol, stereo_complete=True)


def measure(row, graph, function):
    row["atoms"] = len(graph)
    args = ()
    large = row["model"] in PRUNED_ONLY
    if row["bond"]:
        bond = tuple(map(int, row["bond"].split("-")))
        assert frozenset(bond) in graph.bonds
        args = (bond,)
    row.update(measure_calls(function, graph, args, pruned_only=large))


def measure_calls(function, graph, args=(), *, pruned_only=False):
    """Time the public API, leaving graph construction and answer checks outside the timer."""
    row = {}
    modes = ["pruned"] if pruned_only else list(MODES)
    samples = {mode: [] for mode in modes}
    # One warm-up followed by five pairs with alternating order.
    for i in range(6):
        for mode in reversed(modes) if i in (2, 4) else modes:
            kwargs = MODES[mode]
            faulthandler.dump_traceback_later(600, exit=True)
            try:
                start = perf_counter_ns()
                answer = function(graph, *args, **kwargs)
                elapsed = perf_counter_ns() - start
            finally:
                faulthandler.cancel_dump_traceback_later()
            expected = row.setdefault("answer", answer)
            assert answer == expected > 0, (function.__name__, answer, expected)
            if i:
                row[f"{mode}_{i}_ns"] = elapsed
                samples[mode].append(elapsed)
    for mode in modes:
        row[mode + "_ms"] = median(samples[mode]) / 1e6
    if not pruned_only:
        row["speedup"] = median(samples["exhaustive"]) / median(samples["pruned"])
    return row


def repeat(rows, output):
    from stereomolgraph.algorithms import symmetry
    from transition_states import transition_states

    graphs = {f"ts-{i:02}-{name}": graph for i, (name, graph) in enumerate(transition_states(), 1)}
    for row in rows:
        name = row["name"]
        if name not in graphs:
            graphs[name] = molecule(row)
        measure(row, graphs[name], getattr(symmetry, row["api"]))
    # Check each bond independently with distinct endpoint labels, outside the timer.
    for row in rows:
        if row["group"] != "control":
            continue
        graph = graphs[row["name"]]
        labels = list(graph.atom_types)
        atoms = list(graph.atoms)
        for label, atom in enumerate(map(int, row["bond"].split("-")), 1):
            labels[atoms.index(atom)] = -label
        row["stabilizer"] = symmetry.symmetry_number(graph, atom_labels=labels,
                                                    prune_automorphisms=True)
    summary(rows)
    # Six methyl groups and two independent permutations of three branches.
    orders = [symmetry.symmetry_number(graphs["bond-01"], **kw) for kw in MODES.values()]
    assert all(n == 3**6 * 3**2 for n in orders)
    print("bond-01 molecular symmetry number", *orders)
    for smiles in ("C(c1cc(CF)cc(CF)c1)F", "C(c1cc(cc(CF)c1)CF)F"):
        graph = molecule(dict(name="order", smiles=smiles, model=""))
        values = [symmetry.external_symmetry_number(graph, **kw) for kw in MODES.values()]
        orders = [symmetry.symmetry_number(graph, **kw) for kw in MODES.values()]
        assert orders[0] == orders[1]
        print(smiles, "molecular", orders[0], "external (exhaustive, pruned)", *values)
        assert values[0] == values[1]
    with output.open("x", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=[*rows[0], "stabilizer"])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    with INPUTS.open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    if args.worker:
        repeat(rows, args.worker)
    else:
        folder = Path("results") / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        folder.mkdir(parents=True)
        output = folder / "rotors.csv"
        print("Measurements", output, flush=True)
        subprocess.run([sys.executable, "-B", __file__, "--worker", output],
                       timeout=600, check=True)
