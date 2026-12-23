"""Is a polymer somewhat feasible to make? Three rules, all based on polymers that have been made.

1. Every atom's immediate surroundings occur in a measured polymer.
2. Every ring system occurs in a measured polymer.
3. Its synthetic accessibility (SA) score is no worse than 95% of measured polymers.

This is a filter for odd structures, not proof that a synthesis exists. Only the structures of
measured polymers are used here, never their Tg.
SA score: Ertl and Schuffenhauer, Journal of Cheminformatics 2009, 1, 8, as shipped with RDKit.
Run: python -m polyshield.feasible
"""

import json
import os
import pickle
import sys
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool

import numpy as np
import pandas as pd
from rdkit import Chem, RDConfig

from . import config, features, polymer

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # noqa: E402

ODD_ATOMS, ODD_RINGS, TOO_HARD = "unseen surroundings", "unseen ring system", "high SA score"


def ways_to_cut(smiles):
    """The same repeat unit cut at each single bond along its main chain, as molecules."""
    unit = Chem.MolFromSmiles(smiles)
    (_, head, bond), (_, tail, _) = polymer.ends(unit)
    path = Chem.GetShortestPath(unit, head, tail) if head != tail else ()
    out = [unit]
    if len(path) < 3 or bond != Chem.BondType.SINGLE:
        return out
    for a, b in zip(path, path[1:]):
        link = unit.GetBondBetweenAtoms(a, b)
        if link.IsInRing() or link.GetBondType() != Chem.BondType.SINGLE:
            continue
        edit = Chem.RWMol(unit)
        edit.RemoveBond(a, b)
        edit.AddBond(head, tail, Chem.BondType.SINGLE)
        ends = [n.GetIdx() for n in edit.GetAtoms() if n.GetAtomicNum() == 0]
        for end, atom in zip(ends, (a, b)):
            edit.RemoveBond(end, edit.GetAtomWithIdx(end).GetNeighbors()[0].GetIdx())
            edit.AddBond(end, atom, Chem.BondType.SINGLE)
        made = edit.GetMol()
        Chem.SanitizeMol(made)
        out.append(made)
    return out


def sa_score(smiles):
    """SA score from 1 (easy) to 10 (hard), with hydrogen on both ends. The easiest cut counts."""
    scores = []
    for unit in ways_to_cut(smiles):
        edit = Chem.RWMol(unit)
        for atom in edit.GetAtoms():
            if atom.GetAtomicNum() == 0:
                atom.SetAtomicNum(1)
        scores.append(sascorer.calculateScore(Chem.RemoveHs(edit.GetMol())))
    return min(scores)


def parts(smiles):
    """(SA score, atom surroundings, ring systems) of a usable polymer."""
    around = polymer.environments(smiles, config.load()["feasibility"]["surroundings_radius"])
    rings = features.ring_set(smiles)
    return sa_score(smiles), frozenset(around or ()), frozenset(r for r in (rings or "").split(".") if r)


def reasons(found, reference, own=0):
    """Why a polymer fails, or [] if it passes. own=1 stops a measured polymer vouching for itself."""
    score, around, rings = found
    fails = {ODD_ATOMS: any(reference["surroundings"][x] <= own for x in around),
             ODD_RINGS: any(reference["rings"][x] <= own for x in rings), TOO_HARD: score > reference["sa_limit"]}
    return [name for name, failed in fails.items() if failed]


@lru_cache(maxsize=1)
def reference():
    with open(config.local_dir() / "models" / "feasible.pkl", "rb") as f:
        return pickle.load(f)


def check(smiles):
    """(SA score, "" if feasible or the first reason it isn't)."""
    found = parts(smiles)
    return found[0], next(iter(reasons(found, reference())), "")


def main(workers=3):
    s = config.load()["feasibility"]
    measured = pd.read_csv(config.local_dir() / "measured_tg.csv").smiles
    pi1m = pd.read_csv(config.local_dir() / "pi1m" / "labels" / "000.csv", nrows=s["pi1m_checked"]).smiles
    with Pool(workers) as pool:
        made, other = (pool.map(parts, list(x), chunksize=50) for x in (measured, pi1m))
    known = {"surroundings": Counter(x for f in made for x in f[1]), "rings": Counter(x for f in made for x in f[2]),
             "sa_limit": float(np.percentile([f[0] for f in made], s["sa_percentile"]))}
    with open(config.local_dir() / "models" / "feasible.pkl", "wb") as f:
        pickle.dump(known, f)

    def shares(found, own):
        why = [reasons(f, known, own) for f in found]
        return {"polymers": len(why), "passing": float(np.mean([not w for w in why])),
                **{f"failing: {name}": float(np.mean([name in w for w in why])) for name in (ODD_ATOMS, ODD_RINGS, TOO_HARD)}}

    out = {"sa_limit": known["sa_limit"], "measured_polymers_judged_by_the_others": shares(made, 1), "pi1m": shares(other, 0)}
    (config.ROOT / "results" / "feasibility.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
