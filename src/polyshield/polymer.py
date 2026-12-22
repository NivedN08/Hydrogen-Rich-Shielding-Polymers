"""Describe a polymer in a way that doesn't depend on how its repeat unit is written.

The same chain can be cut at different bonds (*CC(*)C or *C(C)C*), or written with a
longer unit (*C* or *CC*). Here every atom is described by its surroundings in the
actual chain, so all of these give the same answer.
"""

from collections import Counter
from functools import reduce
from math import gcd

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
KEY_RADIUS = 8


def ends(mol):
    """Attachment points as (dummy atom, neighbour, bond type), or None if not a linear unit."""
    dummies = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 2 or any(a.GetDegree() != 1 for a in dummies):
        return None
    out = []
    for atom in dummies:
        bond = atom.GetBonds()[0]
        out.append((atom.GetIdx(), bond.GetOtherAtomIdx(atom.GetIdx()), bond.GetBondType()))
    if out[0][2] != out[1][2] or out[0][1] == out[1][0]:
        return None
    return out


def _backbone_length(mol, tips):
    return len(Chem.GetShortestPath(mol, tips[0][0], tips[1][0])) - 2


def chain(smiles, reach):
    """Join copies of the repeat unit so its middle copy sees `reach` bonds each way.

    Returns (molecule, atom indices of the middle copy) or None.
    """
    unit = Chem.MolFromSmiles(smiles)
    tips = ends(unit) if unit is not None else None
    if tips is None:
        return None
    side = reach // _backbone_length(unit, tips) + 1
    copies, n = 2 * side + 1, unit.GetNumAtoms()
    joined = reduce(Chem.CombineMols, [unit] * copies)
    edit = Chem.RWMol(joined)
    (_, head, bond), (_, tail, _) = tips
    for i in range(copies - 1):
        edit.AddBond(i * n + tail, (i + 1) * n + head, bond)
    middle = {side * n + a.GetIdx() for a in unit.GetAtoms() if a.GetAtomicNum() > 0}
    for atom in edit.GetAtoms():
        atom.SetBoolProp("middle", atom.GetIdx() in middle)
    first, last = tips[0][0], (copies - 1) * n + tips[1][0]
    drop = [a.GetIdx() for a in edit.GetAtoms()
            if a.GetAtomicNum() == 0 and a.GetIdx() not in (first, last)]
    for index in sorted(drop, reverse=True):
        edit.RemoveAtom(index)
    mol = edit.GetMol()
    if Chem.SanitizeMol(mol, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    return mol, [a.GetIdx() for a in mol.GetAtoms() if a.GetBoolProp("middle")]


def environments(smiles, radius):
    """Count the surroundings of each heavy atom, out to `radius` bonds. None if unusable."""
    built = chain(smiles, radius + 1)
    if built is None:
        return None
    mol, middle = built
    maker = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, includeRedundantEnvironments=True)
    extra = rdFingerprintGenerator.AdditionalOutput()
    extra.AllocateAtomToBits()
    maker.GetSparseCountFingerprint(mol, additionalOutput=extra)
    per_atom = extra.GetAtomToBits()
    return Counter(bit for index in middle if mol.GetAtomWithIdx(index).GetAtomicNum() > 1
                   for bit in per_atom[index])


def key(smiles):
    """The same text for every way of writing one polymer. Ignores stereochemistry."""
    counts = environments(smiles, KEY_RADIUS)
    if not counts:
        return None
    share = reduce(gcd, counts.values())
    return " ".join(f"{bit}:{n // share}" for bit, n in sorted(counts.items()))
