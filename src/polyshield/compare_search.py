"""Score the finished searches with the judge model. Run once, after every search is done.

A hit meets the goal by the judge model and is not already measured. A dependable hit is also
familiar to the judge (similar enough to a polymer it learned from) and feasible (feasible.py).
Every share is out of all strings written, including unusable and repeated ones.
Run: python -m polyshield.compare_search
"""

import json
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import config, features, scoring, tg
from .build_tg import two_halves
from .evaluate_generator import across_runs, already_in, measured_identities
from .label_pi1m import load_model
from .loop import add_feasibility
from .train_generator import load_polymers

GOALS = ["hydrogen_mass_fraction", "tg_c", "aromatic_atom_fraction"]      # more is better for all three


def floor():
    goal = config.load()["goal"]
    return [goal["hydrogen_mass_fraction_min"], goal["tg_min_c"], goal["aromatic_atom_fraction_min"]]


def beaten(points, by):
    """For each point, whether some row of `by` is at least as good on every goal."""
    points, by = np.asarray(points, float).reshape(-1, 3), np.asarray(by, float).reshape(-1, 3)
    return np.array([bool((by >= p).all(1).any()) for p in points], dtype=bool)


def volume(points, low):
    """Volume between `low` and the surface formed by the best trade-offs (hypervolume, three goals)."""
    gain = np.asarray(points, float).reshape(-1, 3) - np.asarray(low, float)
    gain = gain[(gain > 0).all(1)]
    gain = gain[np.argsort(-gain[:, 2], kind="stable")]
    total = 0.0
    for i in range(len(gain)):
        below = gain[i + 1, 2] if i + 1 < len(gain) else 0.0
        if gain[i, 2] > below:                      # a slab in which exactly the first i + 1 points count
            level = gain[:i + 1][np.argsort(-gain[:i + 1, 0], kind="stable")]
            best = np.maximum.accumulate(level[:, 1])
            widths = level[:, 0] - np.append(level[1:, 0], 0.0)
            total += (gain[i, 2] - below) * float((widths * best).sum())
    return total


def judge_rows(table, pool, judge, judge_x):
    """The judge's Tg for hydrogen-rich rows, and for hits the similarity to what the judge learned from."""
    goal = config.load()["goal"]
    rich = table[table.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"]].drop_duplicates("identity").copy()
    rich["tg_c"] = np.nan
    for rows in np.array_split(np.arange(len(rich)), max(1, len(rich) // 5000)):
        if len(rows):
            x = np.stack(pool.map(features._row, rich.smiles.iloc[rows].tolist(), chunksize=50))
            rich.iloc[rows, rich.columns.get_loc("tg_c")] = judge.predict(x)
    hits = rich[rich.tg_c >= goal["tg_min_c"]].copy()
    hits["nearest_judged"] = np.nan
    if len(hits):
        x = np.stack(pool.map(features._row, hits.smiles.tolist(), chunksize=20))
        hits["nearest_judged"] = tg.similarity(x, judge_x).max(1)
    return hits


def summarise(table, hits, measured, known, front):
    """Counts for one search. `table` has every string in order, with its round."""
    c, low = config.load(), floor()
    hits = hits[~hits.identity.isin(measured)]
    sure = hits[(hits.nearest_judged >= c["tg_model"]["unfamiliar_similarity"]) & hits.not_feasible.isna()]
    three = sure[sure.aromatic_atom_fraction >= low[2]]
    start = volume(front, low)
    out = {"strings_written": len(table), "usable": int(table.smiles.notna().sum()),
           "different": int(table.identity.dropna().nunique()), "hits": len(hits),
           "dependable_hits": len(sure), "dependable_hits_not_in_pi1m": int((~sure.identity.isin(known)).sum()),
           "dependable_hits_with_all_three_goals": len(three),
           "beyond_the_measured_front": int((~beaten(three[GOALS], front)).sum()),
           "front_volume_gain": volume(np.vstack([front, three[GOALS].to_numpy(float)]), low) / start - 1,
           "dependable_hits_by_round": [int((sure["round"] <= r).sum()) for r in sorted(table["round"].unique())]}
    return {**out, "dependable_hit_share": len(sure) / len(table)}


def measured_front(table):
    """Measured polymers that no other measured polymer beats, among those meeting all three goals."""
    points = table[["hydrogen_mass_fraction", "tg_c", "aromatic_atom_fraction"]].to_numpy(float)
    points = np.unique(points[(points >= floor()).all(1)], axis=0)
    return points[[not beaten(p, np.delete(points, i, 0))[0] for i, p in enumerate(points)]]


def screening(version, count):
    """The `count` best labelled PI1M polymers by the search's own score: plain screening, no generator."""
    settings = config.load()
    table = load_polymers(settings["generator"][version]["parts"])[0]
    table = table[table.hydrogen_mass_fraction >= settings["goal"]["hydrogen_mass_fraction_min"]]
    rank = scoring.cautious_tg(table.tg_steering_c, table.tg_steering_spread_c)
    return table.loc[rank.nlargest(count).index].reset_index(drop=True).assign(round=1)


def read_search(folder, rounds, per_round):
    files = [folder / f"round_{r:02d}.csv" for r in range(1, rounds + 1)]
    table = pd.concat([pd.read_csv(f).assign(round=r) for r, f in enumerate(files, 1)], ignore_index=True)
    assert len(table) == rounds * per_round, f"{folder.name} is not finished"
    return table


def main(version="mac_version", workers=3):
    c, s = config.load(), config.load()["loop"]
    where = config.local_dir() / "loop" / version
    searches = {(arm, seed): read_search(where / f"{arm}_seed{seed}", s["rounds"], s["samples_per_round"])
                for arm in s["arms"] for seed in c["seeds"]}
    measured_table, x, _, _, _, first = two_halves()
    front, measured, judge = measured_front(measured_table), measured_identities(), load_model("judge")
    with Pool(workers) as pool:
        searches[("screening_pi1m", None)] = add_feasibility(screening(version, s["rounds"] * s["samples_per_round"]), pool)
        hits = {k: judge_rows(t, pool, judge, x[~first]) for k, t in searches.items()}
        for (arm, seed), h in hits.items():
            h.to_csv(where / f"hits_{arm}{'' if seed is None else f'_seed{seed}'}.csv", index=False)
        found = pd.concat(hits.values()).smiles.unique()
        known = already_in(pd.read_csv(config.data_path("pi1m")).SMILES.tolist(), found, pool)
    runs = {k: summarise(searches[k], hits[k], measured, known, front) for k in searches}
    each = {arm: [runs[(arm, seed)] for seed in c["seeds"]] for arm in s["arms"]}
    out = {"version": version, "seeds": c["seeds"], "measured_front_polymers": len(front),
           "methods": {arm: across_runs([{k: v for k, v in r.items() if k != "dependable_hits_by_round"} for r in rows])
                       for arm, rows in each.items()},
           "each_seed": each, "screening_pi1m": runs[("screening_pi1m", None)]}
    place = where if version == "test_version" else config.ROOT / "results"      # test runs stay local
    (place / "search.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main()["methods"], indent=2))
