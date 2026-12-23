"""Choose leads from everything the searches found.

The rule is in LEADS.md and was fixed before any candidate was ranked. A third Tg model,
trained on all measured polymers, estimates the chance that a polymer's real Tg meets the goal.
Run: python -m polyshield.leads bar         how far those chances can be trusted (measured polymers only)
     python -m polyshield.leads shortlist   rank the candidates
"""

import json
import sys
from multiprocessing import Pool
from statistics import NormalDist

import numpy as np
import pandas as pd
from rdkit import DataStructs

from . import config, features, scoring, tg
from .build_tg import two_halves
from .compare_tg import load_measured
from .evaluate_generator import already_in, measured_identities

LIKE_CANDIDATES = (0.3, 0.6)        # similarity to the training data, about where generated polymers fall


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


if __name__ == "__main__":
    results = config.ROOT / "results"
    if sys.argv[1] == "bar":
        found = bar()
        (results / "lead_bar.json").write_text(json.dumps(found, indent=2) + "\n")
        print(json.dumps(found, indent=2))
    else:
        best, notes = shortlist()
        best.to_csv(config.local_dir() / "lead_shortlist.csv", index=False)
        (results / "lead_steps.json").write_text(json.dumps(notes, indent=2) + "\n")
        print(json.dumps(notes, indent=2))
