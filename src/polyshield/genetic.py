"""A genetic algorithm that edits polymers by hand-written rules, as a comparison for the generator.

The kinds of edit follow the graph-based genetic algorithm of Jensen, Chemical Science 2019,
10, 3567, adapted to repeat units: the two chain ends are never edited, and joining parts of
two polymers always gives a unit with two ends.
"""

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from . import config

RDLogger.DisableLog("rdApp.*")
ATOM = "[!#0:{}]"
CUT = Chem.MolFromSmarts("[!#0]-;!@[!#0]")
NEW_ATOMS = ["C", "N", "O", "F", "S", "Cl"]
OLD_ATOMS = ["#6", "#7", "#8", "#9", "#16", "#17"]


def _add_atom(rng):
    if rng.random() < 0.65:
        return f"[!#0;!H0:1]>>[*:1]-{rng.choice(NEW_ATOMS)}"
    return f"[!#0;!H0;!H1:1]>>[*:1]={rng.choice(['C', 'N', 'O'])}"


def _insert_atom(rng):
    return f"[*:1]-[!#0:2]>>[*:1]-{rng.choice(['C', 'N', 'O', 'S'])}-[*:2]"


def _delete_atom(rng):
    return rng.choice(["[*:1]~[!#0;D1]>>[*:1]", "[*:1]~[!#0;D2]~[!#0:2]>>[*:1]-[*:2]"])


def _change_atom(rng):
    old = rng.integers(len(OLD_ATOMS))
    new = rng.choice([a for i, a in enumerate(NEW_ATOMS) if i != old])
    where = ";D1" if new in ("F", "Cl") else ""         # these can only sit at the end of a branch
    return f"[{OLD_ATOMS[old]}{where}:1]>>[{new}:1]"


def _change_bond(rng):
    return rng.choice(["[!#0:1]=,#[!#0:2]>>[*:1]-[*:2]", "[!#0;!H0:1]-[!#0;!H0:2]>>[*:1]=[*:2]"])


def _add_ring(rng):
    size = rng.choice([3, 4, 5, 6], p=[0.05, 0.05, 0.45, 0.45])
    middle = "".join(f"~[!#0:{i}]" for i in range(2, size))
    kept = "".join(f"~[*:{i}]" for i in range(2, size))
    return f"[!#0;!r;!H0:1]{middle}~[!#0;!r;!H0:{size}]>>[*:1]1{kept}~[*:{size}]1"


def _open_ring(rng):
    return "[!#0:1]-@[!#0:2]>>([*:1].[*:2])"


EDITS = [_add_atom, _insert_atom, _delete_atom, _change_atom, _change_bond, _add_ring, _open_ring]


def mutate(smiles, rng, tries=20):
    """One random small edit. A rule that doesn't fit this polymer is swapped for another."""
    mol = Chem.MolFromSmiles(smiles)
    for _ in range(tries):
        made = AllChem.ReactionFromSmarts(str(EDITS[rng.integers(len(EDITS))](rng))).RunReactants((mol,))
        if made:
            return Chem.MolToSmiles(made[rng.integers(len(made))][0])
    return smiles


def _pieces(smiles, rng):
    """Cut one single bond outside rings. Two pieces, each marked where it was cut, or None."""
    mol = Chem.MolFromSmiles(smiles)
    bonds = mol.GetSubstructMatches(CUT)
    if not bonds:
        return None
    a, b = bonds[rng.integers(len(bonds))]
    cut = Chem.FragmentOnBonds(mol, [mol.GetBondBetweenAtoms(a, b).GetIdx()], dummyLabels=[(9, 9)])
    return Chem.GetMolFrags(cut, asMols=True)


def _marks(piece, isotope):
    return [a.GetIdx() for a in piece.GetAtoms() if a.GetAtomicNum() == 0 and a.GetIsotope() == isotope]


def cross(first, second, rng, tries=20):
    """Join a piece of one polymer to a piece of the other so the result has two chain ends."""
    for _ in range(tries):
        a, b = _pieces(first, rng), _pieces(second, rng)
        if a is None or b is None:
            break
        pairs = [(p, q) for p in a for q in b if len(_marks(p, 0)) + len(_marks(q, 0)) == 2]
        if not pairs:
            continue
        p, q = pairs[rng.integers(len(pairs))]
        edit, shift = Chem.RWMol(Chem.CombineMols(p, q)), p.GetNumAtoms()
        x, y = _marks(p, 9)[0], _marks(q, 9)[0] + shift
        edit.AddBond(edit.GetAtomWithIdx(x).GetNeighbors()[0].GetIdx(),
                     edit.GetAtomWithIdx(y).GetNeighbors()[0].GetIdx(), Chem.BondType.SINGLE)
        for i in sorted((x, y), reverse=True):
            edit.RemoveAtom(i)
        return Chem.MolToSmiles(edit)
    return first


def children(parents, count, rng):
    """Write `count` new strings from `parents` (best first). Every one is kept, usable or not."""
    rate = config.load()["loop"]["genetic_mutation_rate"]
    odds = np.arange(len(parents), 0, -1) / (len(parents) * (len(parents) + 1) / 2)
    out = []
    for _ in range(count):
        a, b = rng.choice(len(parents), 2, p=odds)
        child = cross(parents[a], parents[b], rng) if a != b else parents[a]
        if a == b or rng.random() < rate:
            child = mutate(child, rng)
        out.append(child)
    return out
