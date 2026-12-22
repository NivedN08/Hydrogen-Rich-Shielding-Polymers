"""Shielding properties calculated directly from a polymer's repeat unit.

No machine learning. Mass attenuation coefficients (MAC) are NIST XCOM elemental
values, averaged by mass. Hydrogen is always counted, and the attachment points
(*) of the repeat unit have no mass.
"""

from collections import Counter
from functools import lru_cache
from multiprocessing import Pool

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

from . import config

RDLogger.DisableLog("rdApp.*")
_PERIODIC = Chem.GetPeriodicTable()


@lru_cache(maxsize=1)
def _elements():
    """Symbol -> (atomic weight, MAC at each configured energy)."""
    path = config.ROOT / "src/polyshield/data/nist_xcom.csv"
    table = pd.read_csv(path, keep_default_na=False)
    columns = [f"kev_{e}" for e in config.load()["shielding"]["photon_energies_kev"]]
    return {row.symbol: (_PERIODIC.GetAtomicWeight(row.symbol), table.loc[i, columns].to_numpy(float))
            for i, row in enumerate(table.itertuples())}


def composition(mol):
    """Atoms per repeat unit, with implicit hydrogens and without attachment points."""
    counts = Counter()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue
        counts[atom.GetSymbol()] += 1
        counts["H"] += atom.GetTotalNumHs()
    return +counts


def mac_names():
    return [f"mac_{e}_kev" for e in config.load()["shielding"]["photon_energies_kev"]]


def properties(smiles):
    """Properties of one repeat unit, or None if it can't be read or isn't covered.

    Isotope labels are ignored, so a deuterated polymer gets its ordinary formula.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    counts = composition(mol)
    known = _elements()
    if not counts or any(symbol not in known for symbol in counts):
        return None
    grams = {symbol: n * known[symbol][0] for symbol, n in counts.items()}
    total = sum(grams.values())
    mac = sum(g / total * known[symbol][1] for symbol, g in grams.items())
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    return {
        "hydrogen_mass_fraction": grams.get("H", 0.0) / total,
        "aromatic_atom_fraction": sum(a.GetIsAromatic() for a in heavy) / max(len(heavy), 1),
        **dict(zip(mac_names(), map(float, mac))),
    }


def table(smiles_list, workers=6):
    """Properties for many repeat units, in order. Unreadable rows are NaN."""
    smiles_list = list(smiles_list)
    if len(smiles_list) < 20_000:   # small jobs are faster without extra processes
        rows = map(properties, smiles_list)
    else:
        with Pool(workers) as pool:
            rows = pool.map(properties, smiles_list, chunksize=2000)
    columns = ["hydrogen_mass_fraction", "aromatic_atom_fraction", *mac_names()]
    blank = dict.fromkeys(columns, np.nan)
    return pd.DataFrame([row or blank for row in rows], columns=columns)
