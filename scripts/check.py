"""Reproduce the untimed checks on the molecular models."""

from itertools import combinations
from math import prod
from unittest.mock import patch

from rdkit import Chem
from stereomolgraph.algorithms import isomorphism as iso
from stereomolgraph.algorithms.symmetry import symmetry_number

from benchmark import diagnostic
from ethane import main as ethane_trace
from molecules import MODELS, PAIRS, inputs


def methane():
    graph, labels, _ = inputs("round0")
    matches = iso.vf2pp_all_isomorphisms(graph, graph, atom_labels=(labels, labels), stereo=True)
    images = sorted(tuple(p[i] for i in range(1, 5)) for p in matches)
    assert len(set(images)) == len(images) == 12
    print("Table 1, methane targets for hydrogens 1-4")
    for start in range(0, 12, 3):
        print(*images[start:start + 3])


def trace_branch():
    graph, labels, info = inputs("methyl2")
    connectivity, stereo = iso._graph_feasibility, iso._stereo_feasibility
    total, branch = 0, []

    def trial(u, v, state, params):
        nonlocal total
        total += 1
        ok = connectivity(u, v, state, params)
        if state.mapping.get(0) == 2:
            branch.append((total, len(state.mapping), u, v, "pass" if ok else "connectivity"))
        return ok

    def orientation(u, v, state, params):
        ok = stereo(u, v, state, params)
        if state.mapping.get(0) == 2 and not ok:
            branch[-1] = (total, len(state.mapping), u, v, "stereo")
        return ok

    with patch.object(iso, "_graph_feasibility", trial), patch.object(iso, "_stereo_feasibility", orientation):
        sigma = symmetry_number(graph, atom_labels=labels, prune_automorphisms=True)
    assert sigma == info["sigma"] and any(b[-1] == "stereo" for b in branch)
    print(f"B, carbon 0 -> 2, {len(branch)} of {total} trials")
    print("trial depth source target result")
    for event in branch:
        print(*event)


def check_configuration(graph, info, generators):
    """Test chain reversal and handedness independently of the SMG stereo test."""
    rd = Chem.MolFromSmiles(info["smiles"])
    path = Chem.GetShortestPath(rd, 0, rd.GetNumAtoms()-1)
    reverse = path[::-1]
    allowed = info["example"].startswith("allS")
    for stereo in (False, True):
        matches = rd.GetSubstructMatches(rd, uniquify=False, useChirality=stereo)
        assert any(tuple(p[i] for i in path) == reverse for p in matches) == (allowed or not stereo)
    methyls = {frozenset(h.GetIdx() for h in c.GetNeighbors() if h.GetAtomicNum() == 1)
               for c in Chem.AddHs(rd).GetAtoms() if c.GetAtomicNum() == 6}
    methyls = {group for group in methyls if len(group) == 3}
    assert len(generators) == len(methyls) + int(allowed)
    reversals = 0
    for p in generators:
        moved = frozenset(i for i in graph.atoms if p[i] != i)
        if tuple(p[i] for i in path) == reverse:
            reversals += 1
            assert len(moved) == len(graph)
        else:
            assert moved in methyls and {p[i] for i in moved} == moved
            methyls.remove(moved)
        for atom, d in graph.stereo.items():
            target = graph.stereo[p[atom]]
            positions = [target.atoms.index(p[i]) for i in d.atoms[1:]]
            inversions = sum(a > b for a, b in combinations(positions, 2))
            assert d.parity * (-1)**inversions == target.parity
    assert reversals == int(allowed) and not methyls

    original = Chem.MolToSmiles(rd, isomericSmiles=True)
    for atom in rd.GetAtoms():
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            atom.InvertChirality()
    meso = original == Chem.MolToSmiles(rd, isomericSmiles=True)
    assert meso == (info["example"] == "epi2")
    print(info["example"], "meso", meso, "methyl cycles", len(generators)-reversals,
          "atoms moved by reversal", reversals*len(graph))


def check_fullerene(graph, labels):
    """Independently separate proper and improper isometries of the ideal cage."""
    import numpy as np
    from cages import buckyball

    xyz, _ = buckyball()
    proper, improper = set(), set()
    for p in iso.vf2pp_all_isomorphisms(graph, graph, atom_labels=(labels, labels), stereo=False):
        image = tuple(p[i] for i in range(60))
        rotation = np.linalg.lstsq(xyz, xyz[list(image)], rcond=None)[0]
        assert np.allclose(xyz @ rotation, xyz[list(image)])
        assert np.allclose(rotation.T @ rotation, np.eye(3))
        (proper if np.linalg.det(rotation) > 0 else improper).add(image)
    matches = iso.vf2pp_all_isomorphisms(graph, graph, atom_labels=(labels, labels), stereo=True)
    assert len(proper) == len(improper) == 60
    assert {tuple(p[i] for i in range(60)) for p in matches} == proper
    print("C60: stereochemistry selects exactly the 60 proper rotations.")


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O to enable verification.")
    methane()
    ethane_trace()
    trace_branch()
    for key in MODELS.values():
        graph, labels, info = inputs(key)
        stats, generators = diagnostic(graph, labels)
        assert prod(stats["factors"]) == info["sigma"]
        assert set(stats["order"]) == set(graph.atoms)
        assert stats["generators"] <= info["sigma"].bit_length() - 1
        print(key, stats["trials"], "trials,", stats["generators"], "generators,", stats["factors"])
        if key == "c60":
            check_fullerene(graph, labels)
        if key in PAIRS:
            if key.startswith("epi"):
                reference = (list(labels), stats["order"])
            else:
                assert reference == (list(labels), stats["order"])
            check_configuration(graph, info, generators)
    print("Verified atom orders, generator bounds and orbit products for all models.")


if __name__ == "__main__":
    main()
