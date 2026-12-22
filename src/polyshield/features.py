"""Turn polymers into numbers for the Tg model.

`table` describes the real chain, so a polymer gets the same values however its repeat
unit is written. `descriptors_v1` is version 1's list, kept only for comparison.
"""

from multiprocessing import Pool

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from . import config, polymer, shielding

DONOR = Chem.MolFromSmarts("[#7,#8;!H0]")
AMIDE = Chem.MolFromSmarts("[#6](=O)[#7;!H0]")
CHAIN_NAMES = ["hydrogen_mass_fraction", "aromatic_atom_fraction", "mass_per_heavy_atom",
               "main_chain_fraction", "main_chain_ring_fraction", "main_chain_flexible_bonds",
               "side_chain_flexible_bonds", "sp3_fraction", "donor_fraction", "amide_fraction",
               "branch_point_fraction"]


def ring_systems(mol, atoms):
    """Fused, bridged or spiro ring systems that include any of `atoms`, as atom sets."""
    systems = []
    for ring in map(set, mol.GetRingInfo().AtomRings()):
        for other in [s for s in systems if s & ring]:
            ring |= other
            systems.remove(other)
        systems.append(ring)
    return [s for s in systems if s & atoms]


def ring_set(smiles):
    """The distinct ring systems in a polymer, '' if it has none, None if unusable."""
    built = polymer.chain(smiles, 2)
    if built is None:
        return None
    mol, middle = built
    found = {Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(s), isomericSmiles=False)
             for s in ring_systems(mol, set(middle))}
    return ".".join(sorted(found))


def chain_values(smiles):
    """Fractions that depend on the chain, not on how it is written. None if unusable."""
    built = polymer.chain(smiles, 2)
    if built is None:
        return None
    mol, middle = built
    middle = set(middle)
    ends = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    path = list(Chem.GetShortestPath(mol, *ends))
    main = set(path)
    for system in ring_systems(mol, set(path)):
        main |= system

    heavy = [mol.GetAtomWithIdx(i) for i in middle if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
    n = len(heavy)
    flexible = {True: 0.0, False: 0.0}
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        inside = (a in middle) + (b in middle)      # a bond shared with the next unit counts half here
        if not inside or bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing():
            continue
        in_main = a in main and b in main
        ends_free = min(bond.GetBeginAtom().GetDegree(), bond.GetEndAtom().GetDegree()) == 1
        if in_main or not ends_free:                # turning a bond to a lone end atom changes nothing
            flexible[in_main] += inside / 2

    def share(test):
        return sum(map(test, heavy)) / n

    def matches(pattern):
        return sum(m[-1] in middle for m in mol.GetSubstructMatches(pattern, maxMatches=100000)) / n

    basic = shielding.properties(smiles)
    if basic is None:
        return None
    return [
        basic["hydrogen_mass_fraction"], share(lambda a: a.GetIsAromatic()),
        sum(a.GetMass() + a.GetTotalNumHs() * 1.008 for a in heavy) / n,
        share(lambda a: a.GetIdx() in main), share(lambda a: a.GetIdx() in main and a.IsInRing()),
        flexible[True] / n, flexible[False] / n,
        share(lambda a: a.GetHybridization() == Chem.HybridizationType.SP3),
        matches(DONOR), matches(AMIDE), share(lambda a: a.GetDegree() >= 3 and not a.GetIsAromatic()),
    ]


def fingerprint(smiles, radius, bits):
    """Counts of atom surroundings per heavy atom, folded to `bits` columns."""
    counts = polymer.environments(smiles, radius)
    if not counts:
        return None
    out = np.zeros(bits, dtype=np.float32)
    for bit, count in counts.items():
        out[bit % bits] += count
    return out / (out.sum() / (radius + 1))


def _row(smiles):
    settings = config.load()["tg_model"]
    values = chain_values(smiles)
    bits = fingerprint(smiles, settings["fingerprint_radius"], settings["fingerprint_bits"])
    return None if values is None or bits is None else np.concatenate([values, bits]).astype(np.float32)


def table(smiles_list, workers=6):
    """One row per polymer: the chain values, then the fingerprint. NaN where unusable."""
    smiles_list = list(smiles_list)
    width = len(CHAIN_NAMES) + config.load()["tg_model"]["fingerprint_bits"]
    if len(smiles_list) < 3000:
        rows = map(_row, smiles_list)
    else:
        with Pool(workers) as pool:
            rows = pool.map(_row, smiles_list, chunksize=200)
    blank = np.full(width, np.nan, dtype=np.float32)
    return np.stack([blank if r is None else r for r in rows])


V1_FUNCTIONS = {"NumRings": rdMolDescriptors.CalcNumRings, "LabuteASA": rdMolDescriptors.CalcLabuteASA,
                "NumHeavyAtoms": lambda m: m.GetNumHeavyAtoms()}


def descriptors_v1(smiles_list):
    """Version 1's 17 descriptors of the repeat unit as written."""
    names = config.load()["descriptors_v1"]
    functions = [V1_FUNCTIONS.get(n) or getattr(Descriptors, n) for n in names]
    mols = map(Chem.MolFromSmiles, smiles_list)
    return pd.DataFrame([[f(m) for f in functions] for m in mols], columns=names).to_numpy(np.float32)
