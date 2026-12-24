"""Singly linked C60 models for the bond benchmarks, with delocalized cages."""

from itertools import product

import numpy as np
from stereomolgraph import StereoMolGraph
from stereomolgraph.stereodescriptors import Tetrahedral


def buckyball():
    """Truncate an icosahedron. Each directed edge gives one carbon site."""
    phi = (1 + np.sqrt(5)) / 2
    vertices = np.array([np.roll([0., s, t*phi], i)
                         for s, t in product((-1, 1), repeat=2) for i in range(3)])
    adjacent = np.isclose(np.linalg.norm(vertices[:, None] - vertices, axis=2), 2)
    sites = list(zip(*np.where(adjacent)))
    xyz = np.array([2*vertices[i] + vertices[j] for i, j in sites])
    # The two directions of one edge become the ends of a [6,6] bond.
    partner = sites.index(sites[0][::-1])
    xyz[[1, partner]] = xyz[[partner, 1]]
    edges = np.isclose(np.linalg.norm(xyz[:, None] - xyz, axis=2), 2)
    assert edges.shape == (60, 60) and np.all(edges.sum(axis=1) == 3)
    return xyz, edges


def fullerene_pair(name):
    """Build the dianion, C120H2, or a C60H group on each carbon of ethane.

    Use carbon connectivity, without localizing charge or individual double
    bonds. The order of the three cage neighbors puts exo bonds on the outside.
    """
    assert name in ("fulleride", "hydrofullerene", "fullerenyl-ethane")
    spacer = name == "fullerenyl-ethane"
    graph = StereoMolGraph()
    xyz, edges = buckyball()
    for i in range(122 if spacer else 120):
        graph.add_atom(i, "C")
    for start in (0, 60):
        for i, j in zip(*np.where(np.triu(edges))):
            graph.add_bond(start + int(i), start + int(j))
    bond = (120, 121) if spacer else (0, 60)
    graph.add_bond(*bond)
    for side, start in enumerate((0, 60)):
        partner = bond[side] if spacer else 60-start
        if spacer:
            graph.add_bond(start, partner)
            h = 124 + 2*side
            for i in (h, h+1):
                graph.add_atom(i, "H")
                graph.add_bond(partner, i)
            graph.set_atom_stereo(Tetrahedral((partner, bond[1-side], start, h, h+1), 1))
        caps = [partner]
        if name != "fulleride":
            h = 120 + 2*int(spacer) + side
            graph.add_atom(h, "H")
            graph.add_bond(start+1, h)
            caps.append(h)
        for i, outer in enumerate(caps):
            neighbors = np.flatnonzero(edges[i])
            sign = 1 if np.linalg.det(xyz[neighbors] - xyz[i]) > 0 else -1
            atoms = (start+i, outer, *(start+int(j) for j in neighbors))
            graph.set_atom_stereo(Tetrahedral(atoms, sign))
    return graph, bond
