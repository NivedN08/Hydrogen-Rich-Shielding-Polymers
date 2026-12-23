"""Choose leads from everything the searches found.

The rule is in LEADS.md and was fixed before any candidate was ranked. A third Tg model,
trained on all measured polymers, estimates the chance that a polymer's real Tg meets the goal.
Run: python -m polyshield.leads bar         how far those chances can be trusted (measured polymers only)
     python -m polyshield.leads shortlist   rank the candidates
     python -m polyshield.leads compare     describe the leads that passed the check by hand, draw them and write ROUTES.md
"""

import json
import sys
from multiprocessing import Pool
from statistics import NormalDist

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Draw

from . import config, features, polymer, routes, scoring, shielding, tg
from .build_tg import two_halves
from .compare_tg import load_measured
from .evaluate_generator import already_in, measured_identities

LIKE_CANDIDATES = (0.3, 0.6)        # similarity to the training data, about where generated polymers fall

KNOWN = {"Polyethylene": "*CC*", "Addition polynorbornene": "*C1C2CCC(C2)C1*",
         "PEEK": "*Oc1ccc(Oc2ccc(C(=O)c3ccc(*)cc3)cc2)cc1",
         "Kapton": "*c1ccc(Oc2ccc(N3C(=O)c4cc5c(cc4C3=O)C(=O)N(*)C5=O)cc2)cc1"}

EASY_STEPS = 2       # leads needing at most this many steps in total are listed as the easiest to make


def chance(value, spread):
    """Chance that the real Tg meets the goal, using the widened error bars."""
    steps = (np.asarray(value) - config.load()["goal"]["tg_min_c"]) / (scoring.widening() * np.asarray(spread))
    return np.array([NormalDist().cdf(s) for s in np.atleast_1d(steps)])


def bar():
    """Of held-back measured polymers given at least the minimum chance, how many really pass."""
    c, table = config.load(), load_measured()
    rows = pd.read_csv(config.local_dir() / "tg_predictions_gaussian.csv", dtype={"part": str})
    rows = rows[(table.quality.to_numpy() == "ok")[rows.row]]
    rows = rows.assign(chance=chance(rows.predicted, rows.spread))
    out = {"min_chance": c["leads"]["min_chance"]}
    for split in ("random", "rings", "family"):             # each polymer counts once per test
        one = rows[rows.split == split].groupby("row")[["chance", "measured", "nearest", "hydrogen"]].mean()
        called = one[(one.chance >= c["leads"]["min_chance"]) & (one.nearest >= LIKE_CANDIDATES[0])]
        groups = {"like_candidates": called[called.nearest < LIKE_CANDIDATES[1]],
                  "hydrogen_rich": called[called.hydrogen >= c["goal"]["hydrogen_mass_fraction_min"]]}
        out[split] = {name: {"called": len(g), "correct": int((g.measured >= c["goal"]["tg_min_c"]).sum())}
                      for name, g in groups.items()}
    return out


def candidates_found(version="mac_version"):
    """Every dependable hit from every search, once each, with the methods that found it."""
    c, where = config.load(), config.local_dir() / "loop" / version
    names = [f"{arm}_seed{seed}" for arm in c["loop"]["arms"] for seed in c["seeds"]] + ["screening_pi1m"]
    table = pd.concat([pd.read_csv(where / f"hits_{n}.csv").assign(found_by=n) for n in names], ignore_index=True)
    table = table[(table.nearest_judged >= c["tg_model"]["unfamiliar_similarity"]) & table.not_feasible.isna()]
    found_by = table.groupby("identity").found_by.agg(lambda s: " ".join(sorted(set(s))))
    return table.drop_duplicates("identity").drop(columns="found_by").merge(found_by.rename("found_by"), on="identity")


def both_models_agree(table):
    c = config.load()
    return table[(table.tg_steering_c >= c["goal"]["tg_min_c"]) & (table.tg_c >= c["goal"]["tg_min_c"])
                 & (table.nearest_measured >= c["tg_model"]["unfamiliar_similarity"])]


def one_per_group(table):
    """Best chance first, leaving out anything similar to a better one."""
    alike = 1 - config.load()["diversity"]["butina_distance_cutoff"]
    table = table.sort_values(["chance", "identity"], ascending=[False, True])
    rows, kept = [], []
    for i, mark in enumerate(scoring.fingerprints(table.smiles)):
        if not kept or max(DataStructs.BulkTanimotoSimilarity(mark, kept)) < alike:
            rows.append(i)
            kept.append(mark)
    return table.iloc[rows]


def shortlist(workers=3):
    c = config.load()
    steps = {}
    table = candidates_found()
    steps["dependable hits from all searches"] = len(table)
    table = both_models_agree(table[~table.identity.isin(measured_identities())])
    steps["both models agree, familiar to both"] = len(table)
    measured, x, sim, y, _, _ = two_halves()
    final = tg.GaussianProcess(0).fit(x, y, sim)
    with Pool(workers) as pool:
        rows = np.stack(pool.map(features._row, table.smiles, chunksize=20))
        near = tg.similarity(rows, final.x)
        value, spread = final.predict(rows, near, spread=True)
        table = table.assign(tg_final_c=value, tg_final_range_c=NormalDist().inv_cdf(0.95) * scoring.widening() * spread,
                             nearest_any_measured=near.max(1), chance=chance(value, spread))
        table = table[table.chance >= c["leads"]["min_chance"]]
        steps["chance high enough"] = len(table)
        if len(table):
            known = already_in(pd.read_csv(config.data_path("pi1m")).SMILES.tolist(), table.smiles.tolist(), pool)
            table = table[~table.identity.isin(known)]
    steps["not in PI1M"] = len(table)
    table = one_per_group(table)
    steps["one per group of similar structures"] = len(table)
    return table, {"trained_on": len(y), "steps": steps}


def crowding(smiles):
    """How many places next to the hard-to-form bonds are taken, at the most crowded one of each kind.

    rings   the four places beside a bond between two rings, or beside an oxygen joining two rings
    hinge   the two places beside a ring's bond to a carbon that joins it to another ring
    A carbon without hydrogen, such as a tert-butyl group, takes two places.
    """
    mol = polymer.chain(smiles, 6)[0]
    Chem.FastFindRings(mol)
    bare = lambda atom: atom.GetSymbol() == "C" and not atom.GetIsAromatic() and atom.GetTotalNumHs() == 0

    def taken(atom, bond_to):
        count = 0
        for beside in atom.GetNeighbors():
            if beside.GetIdx() == bond_to or not beside.GetIsAromatic():
                continue
            for group in beside.GetNeighbors():
                bond = mol.GetBondBetweenAtoms(beside.GetIdx(), group.GetIdx())
                if group.GetAtomicNum() and not bond.GetIsAromatic():
                    count += 2 if bare(group) else 1
        return count

    out = {"rings": 0, "hinge": 0}
    for atom in mol.GetAtoms():
        rings = [n for n in atom.GetNeighbors() if n.GetIsAromatic()
                 and not mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).IsInRing()]
        if atom.GetIsAromatic():
            for other in rings:
                out["rings"] = max(out["rings"], taken(atom, other.GetIdx()) + taken(other, atom.GetIdx()))
        elif atom.GetSymbol() == "O" and len(rings) == 2:
            out["rings"] = max(out["rings"], sum(taken(r, atom.GetIdx()) for r in rings))
        elif bare(atom) and any(n.GetTotalNumHs() < 3 for n in atom.GetNeighbors() if n not in rings[:1]):
            out["hinge"] = max([out["hinge"], *(taken(r, atom.GetIdx()) for r in rings)])
    return out


def has_room(smiles):
    found = crowding(smiles)
    return found["rings"] <= 2 and found["hinge"] <= 1


def draw(rows, name, per_row):
    """Draw repeat units to figures/<name>.svg."""
    picture = Draw.MolsToGridImage(
        [Chem.MolFromSmiles(r["smiles"]) for r in rows], molsPerRow=per_row, subImgSize=(380, 280), useSVG=True,
        legends=[f"{r['name']}: {r['hydrogen_mass_fraction']:.1%} hydrogen, predicted Tg {r['tg_c']:.0f} C" for r in rows])
    folder = config.ROOT / "figures"
    folder.mkdir(exist_ok=True)
    (folder / f"{name}.svg").write_text(getattr(picture, "data", picture))


def compare():
    """The leads and four known materials, with everything calculated from their formulas."""
    listed = pd.read_csv(config.local_dir() / "lead_shortlist.csv")
    checks = pd.read_csv(config.ROOT / "results" / "lead_checks.csv", keep_default_na=False)
    assert checks.identity.tolist() == listed.identity.tolist(), "the check by hand is for a different shortlist"
    steps = {r["name"]: sum(len(m["steps"]) for m in r["monomers"]) for r in routes.load()["leads"]}
    rows = []
    for check, (_, r) in zip(checks.itertuples(), listed.iterrows(), strict=True):
        if check.lead == "yes":
            rows.append({"name": check.name, "rank": check.rank, "smiles": r.smiles, **shielding.properties(r.smiles),
                         "tg_c": r.tg_final_c, "tg_90_percent_range_c": r.tg_final_range_c, "chance": r.chance,
                         "tg_judge_c": r.tg_c, "tg_steering_c": r.tg_steering_c, "nearest_any_measured": r.nearest_any_measured,
                         "sa_score": r.sa_score, "steps_to_monomers": steps[check.name], "found_by": r.found_by.split()})
    rows.sort(key=lambda r: int(r["name"][1:]))
    easiest = [r["name"] for r in rows if r["steps_to_monomers"] <= EASY_STEPS]
    draw(rows, "leads", 4)
    draw([r for r in rows if r["name"] in easiest], "easiest_leads", 4)
    (config.ROOT / "ROUTES.md").write_text(routes.page())
    return {"leads": rows, "easiest": easiest, "known": {name: shielding.properties(s) for name, s in KNOWN.items()}}


if __name__ == "__main__":
    results = config.ROOT / "results"
    if sys.argv[1] == "bar":
        found = bar()
        (results / "lead_bar.json").write_text(json.dumps(found, indent=2) + "\n")
        print(json.dumps(found, indent=2))
    elif sys.argv[1] == "compare":
        found = compare()
        (results / "leads.json").write_text(json.dumps(found, indent=2) + "\n")
        print(json.dumps(found, indent=2))
    else:
        best, notes = shortlist()
        best.to_csv(config.local_dir() / "lead_shortlist.csv", index=False)
        (results / "lead_steps.json").write_text(json.dumps(notes, indent=2) + "\n")
        print(json.dumps(notes, indent=2))
