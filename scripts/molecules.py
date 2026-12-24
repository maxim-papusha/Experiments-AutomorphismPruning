"""Build the Table 4 molecules with the atom numbering used for the timings."""

METHODS = ("post", "stereo", "prune")
# The exhaustive external calculation retains every molecular mapping.
EXTERNAL_PAIRED = "ABCDEFGJMNQRSTW"

# SMILES and backbone multiplicities before and after the stereo test.
CHAINS = {
    "ethane": ("CC", 2, 2),
    "methyl2": ("CC(C)CCC", 2, 1),
    "dimethyl23": ("CC(C)[C@H](C)CC", 2, 1),
    "dimethyl22": ("CC(C)(C)CCC", 6, 3),
    **{f"repeat{r}": ("CC" + "[C@H](C)" * r + "CCC", 1, 1) for r in (3, 7)},
}
OLIGOMERS = {f"{kind}{r}": (kind, r) for kind in ("PP", "PIB") for r in (4, 12, 32)}
ROUNDS = {f"round{k}": k for k in range(4)}
PAIRS = {f"{'epi' if flip else 'allS'}{2*k}": (k, flip)
         for k in (1, 3, 20) for flip in (True, False)}
PANELS = ((*CHAINS, *OLIGOMERS, *ROUNDS), tuple(PAIRS), ("c60",))
MODELS = dict(zip("ABCDEFGHIJKLMNOPQRSTUVW", sum(PANELS, ()), strict=True))


def substitute(k):
    """Replace every H by Me, retaining the indices of existing atoms."""
    from rdkit import Chem

    rd = Chem.AddHs(Chem.MolFromSmiles("C"))
    for _ in range(k):
        for atom in rd.GetAtoms():
            if atom.GetAtomicNum() == 1:
                atom.SetAtomicNum(6)
                atom.SetNoImplicit(False)
        Chem.SanitizeMol(rd)
        rd = Chem.AddHs(rd)
    return rd


def chain(key):
    if key in CHAINS:
        return CHAINS[key]
    if key in OLIGOMERS:
        kind, r = OLIGOMERS[key]
        unit = "[C@H](C)C" if kind == "PP" else "C(C)(C)C"
        # Either methyl branch in a PIB unit can match before the stereo test.
        return "CC" + unit * r + "CCC", 2**r if kind == "PIB" else 1, 1

    k, flip = PAIRS[key]
    left, right = "[C@H](C)", "[C@@H](C)"
    sites = [left] * k + [right] * k
    if flip:
        sites[-1] = left
    # Only the central pair of stereocenters has no methylene spacer.
    smiles = "CC" + "C".join(sites[:k]) + "C".join(sites[k:]) + "CC"
    return smiles, 2, 1 if flip else 2


def inputs(key):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    from stereomolgraph import StereoMolGraph
    from stereomolgraph.algorithms.circular import label_hash
    from stereomolgraph.stereodescriptors import Tetrahedral

    if key == "c60":
        from cages import fullerene

        graph = fullerene()
        labels = label_hash(graph)
        assert len(graph) == len(graph.stereo) == 60 and set(labels) == {6}
        info = dict(example=key, carbons=60, hydrogens=0, smiles="", connectivity=120, sigma=60)
        return graph, labels, info

    if key in ROUNDS:
        rd = substitute(ROUNDS[key])
        smiles = Chem.MolToSmiles(Chem.RemoveHs(rd), canonical=False)
        n = 2 * 3**ROUNDS[key] - 1
        connectivity, sigma = 24 * 6**(n-1), 12 * 3**(n-1)
    else:
        smiles, p, h = chain(key)
        rd = Chem.MolFromSmiles(smiles)
        if key in PAIRS:
            k, flip = PAIRS[key]
            rdCIPLabeler.AssignCIPLabels(rd)
            config = "".join(c.GetProp("_CIPCode") for c in rd.GetAtoms() if c.HasProp("_CIPCode"))
            assert config == "S" * (2*k-1) + ("R" if flip else "S")
        n = rd.GetNumAtoms()
        methyl = sum(c.GetTotalNumHs() == 3 for c in rd.GetAtoms())
        methylene = sum(c.GetTotalNumHs() == 2 for c in rd.GetAtoms())
        connectivity, sigma = p * 6**methyl * 2**methylene, h * 3**methyl
        rd = Chem.AddHs(rd)

    graph = StereoMolGraph.from_rdmol(rd, stereo_complete=True)
    labels = label_hash(graph)
    assert len(graph) == 3*n+2 and len(graph.stereo) == n
    assert list(labels) == list(graph.atom_types) and set(labels) == {1, 6}
    assert all(isinstance(d, Tetrahedral) and d.parity in (-1, 1) for d in graph.stereo.values())
    info = dict(example=key, carbons=n, hydrogens=2*n+2, smiles=smiles,
                connectivity=connectivity, sigma=sigma)
    return graph, labels, info
