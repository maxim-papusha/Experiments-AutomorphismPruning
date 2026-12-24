"""Trace the ethane searches in Tables 2–3 and Figure 4, outside the timings."""

from math import prod
from unittest.mock import patch

from stereomolgraph.algorithms import isomorphism as iso
from stereomolgraph.algorithms._automorphism import stabilizer_orbit
from stereomolgraph.algorithms.symmetry import symmetry_number

from benchmark import postfilter
from molecules import inputs


def trace(mol, labels, method, expected):
    trials = [0] * len(mol)
    completed = []
    check, search = iso._graph_feasibility, iso._vf2pp_search

    def trial(source, target, state, params):
        trials[source] += 1
        return check(source, target, state, params)

    def matches(*args, **kwargs):
        # Record leaves before post-filtering or removal of the identity.
        for mapping in search(*args, **kwargs):
            completed.append(mapping)
            yield mapping

    with (
        patch.object(iso, "_graph_feasibility", trial),
        patch.object(iso, "_vf2pp_search", matches),
    ):
        if method == "VF2++":
            sigma, _ = postfilter(mol, labels)
        else:
            sigma = symmetry_number(
                mol, atom_labels=labels, prune_automorphisms=method == "SAP-VF2++"
            )
    assert sigma == expected
    return trials, completed


def main():
    mol, labels, info = inputs("ethane")
    print("Method       Trials by source atom 0-7       Q   Maps   Fig. 4")
    for method in ("VF2++", "SA-VF2++", "SAP-VF2++"):
        trials, completed = trace(mol, labels, method, info["sigma"])
        branch = sum((p[0], p[1], p[2]) == (0, 1, 2) for p in completed)
        if method != "SAP-VF2++":
            assert len(completed) == info["connectivity" if method == "VF2++" else "sigma"]
        counts = " ".join(f"{n:2}" for n in trials)
        print(f"{method:12} {counts} {sum(trials):8} {len(completed):6} {branch:8}")
        if method == "SAP-VF2++":
            print("Table 2, targets for atoms 0-7 and cumulative group order")
            for k, mapping in enumerate(completed, 1):
                # Count the orbit of atom i with atoms 0 through i-1 fixed.
                order = prod(
                    len(stabilizer_orbit([i], completed[:k], range(i)))
                    for i in range(len(mol))
                )
                print(*(mapping[i] for i in range(len(mol))), f"   {order:2}")
            assert order == info["sigma"]


if __name__ == "__main__":
    main()
