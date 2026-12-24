"""Transition states from Papusha and Copan, https://doi.org/10.5281/zenodo.21100102."""

import stereomolgraph as smg
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral, TrigonalBipyramidal


def transition_states():
    """Reconstruct ts_sym_num.ipynb cells 1-9, preserving its atom numbering."""

    def reaction(elements, bonds):
        graph = smg.StereoCondensedReactionGraph()
        for i, element in enumerate(elements):
            if element:
                graph.add_atom(i, element)
        for a, b in bonds:
            graph.add_bond(a, b)
        return graph

    methane = reaction("CHHHHH", [(0, 1), (0, 2), (0, 3)])
    methane.add_broken_bond(0, 4)
    methane.add_formed_bond(5, 4)
    methane.set_atom_stereo_change(broken=Tetrahedral((0, 1, 2, 3, 4), 1))
    yield "methane", methane.ts()

    ethane = reaction("CHHHCHHHH", [(0, 1), (0, 2), (0, 3), (0, 4), (4, 5), (4, 6)])
    ethane.add_broken_bond(4, 7)
    ethane.add_formed_bond(7, 8)
    ethane.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    ethane.set_atom_stereo_change(broken=Tetrahedral((4, 0, 5, 6, 7), 1))
    yield "ethane", ethane.ts()

    ethene = reaction(
        ("C", "H", "H", None, "C", "H", "H", "H"),
        [(0, 1), (0, 2), (0, 4), (4, 5), (4, 6)],
    )
    ethene.add_formed_bond(4, 7)
    ethene.set_atom_stereo_change(formed=Tetrahedral((4, 0, 5, 6, 7), 1))
    ethene.set_bond_stereo_change(broken=PlanarBond((1, 2, 0, 4, 5, 6), 0))
    yield "ethene", ethene.ts()

    for incoming in ("Cl", "Br"):
        for ligands in ("HHH", "FHH", "FIH"):
            graph = reaction(("C", *ligands, incoming, "Cl"), [(0, 1), (0, 2), (0, 3)])
            graph.add_formed_bond(0, 4)
            graph.add_broken_bond(0, 5)
            graph.set_atom_stereo_change(
                fleeting=TrigonalBipyramidal((0, 4, 5, 1, 2, 3), 1),
                formed=Tetrahedral((0, 1, 2, 3, 4), 1),
                broken=Tetrahedral((0, 1, 2, 3, 5), 1),
            )
            yield f"{incoming}-{ligands}", graph.ts()
