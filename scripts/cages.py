"""Ideal truncated-icosahedral C60 with an oriented surface."""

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


def fullerene():
    """Preserve the cyclic order of cage neighbors as seen from outside."""
    xyz, edges = buckyball()
    graph = StereoMolGraph()
    for i in range(60):
        graph.add_atom(i, "C")
    for i, j in zip(*np.where(np.triu(edges))):
        graph.add_bond(int(i), int(j))
    for i in range(60):
        neighbors = np.flatnonzero(edges[i])
        sign = np.linalg.det(xyz[neighbors] - xyz[i])
        # None marks the outward side of the cage, not an additional atom.
        atoms = (i, None, *map(int, neighbors))
        graph.set_atom_stereo(Tetrahedral(atoms, 1 if sign > 0 else -1))
    return graph
