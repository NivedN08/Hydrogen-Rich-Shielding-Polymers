"""Measure what a trained generator writes.

Every string counts, including unusable and repeated ones. Tg here is the steering
model's prediction, so it shows whether requests are followed, not whether leads are real.
Run: python -m polyshield.evaluate_generator test_version|mac_version [seed] [strings per request]
     python -m polyshield.evaluate_generator mac_version summary    (after every seed is measured)
"""

import json
import sys
import time
from collections import Counter
from hashlib import blake2b
from math import gcd
from multiprocessing import Pool
from statistics import NormalDist

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.ML.Cluster import Butina

from . import candidates, config, generator, tg
from .label_pi1m import load_model
from .train_generator import load_polymers

# None = no request. The rest are (hydrogen mass fraction, Tg in °C), from ordinary to the goal.
REQUESTS = {"none": None, "ordinary": (0.07, 70.0), "hydrogen_rich": (0.10, 0.0), "heat_resistant": (0.05, 230.0)}


def describe_all(strings, pool, steering):
    """One row per string, in the order written. Unusable strings keep their row and a reason."""
    found = pool.map(candidates.describe, strings, chunksize=20)
    table = pd.DataFrame({"written": strings, "smiles": [f[0] for f in found],
                          "identity": [f[1] for f in found], "problem": [f[3] for f in found]})
    good = [i for i, f in enumerate(found) if f[0] is not None]
    for name in ("hydrogen_mass_fraction", "aromatic_atom_fraction", "tg_steering_c", "tg_steering_spread_c",
                 "nearest_measured"):
        table[name] = np.nan
    if good:
        x = np.stack([found[i][2] for i in good])
        value, spread = steering.predict(x, spread=True)
        table.loc[good, ["hydrogen_mass_fraction", "aromatic_atom_fraction"]] = x[:, :2].astype(float)
        table.loc[good, "tg_steering_c"], table.loc[good, "tg_steering_spread_c"] = value, spread
        table.loc[good, "nearest_measured"] = tg.similarity(x, steering.x).max(1)
    return table


def proportions(smiles):
    """The unit's formula in its lowest terms, so a unit written twice over gives the same answer."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    counts = Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum())
    counts["H"] = sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    share = max(1, gcd(*counts.values()))
    return tuple(sorted((element, n // share) for element, n in counts.items()))


def _identity(smiles):
    standard, _ = candidates.inspect(smiles)
    return candidates.identity(standard) if standard else None


def already_in(existing, smiles, pool):
    """Identities of the `existing` polymers that could match one of `smiles`.

    One polymer can be written many ways, but its proportions never change, so only polymers
    with the same proportions are compared in full.
    """
    wanted = {proportions(s) for s in smiles}
    same = [s for s, p in zip(existing, pool.map(proportions, existing, chunksize=2000)) if p in wanted]
    return set(pool.map(_identity, same, chunksize=200)) - {None}


def measured_identities():
    keys = pd.read_csv(config.local_dir() / "measured_tg.csv").key
    return {blake2b(k.encode(), digest_size=12).hexdigest() for k in keys}


def groups(smiles):
    """Number of clusters of similar structures, so near-copies aren't counted as variety."""
    settings = config.load()["diversity"]
    maker = rdFingerprintGenerator.GetMorganGenerator(radius=settings["fingerprint_radius"],
                                                      fpSize=settings["fingerprint_bits"])
    prints = [maker.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]
    gaps = [1 - v for i in range(1, len(prints)) for v in DataStructs.BulkTanimotoSimilarity(prints[i], prints[:i])]
    return len(Butina.ClusterData(gaps, len(prints), settings["butina_distance_cutoff"], isDistData=True))


def closer_look(hits, known, goal, widening):
    """How far to trust the polymers that meet the goal by the steering model."""
    if not len(hits):
        return {"polymers": 0}
    limit = config.load()["tg_model"]["unfamiliar_similarity"]
    low = hits.tg_steering_c - NormalDist().inv_cdf(0.95) * widening * hits.tg_steering_spread_c
    return {"polymers": len(hits), "new": int((~hits.identity.isin(known)).sum()), "groups": groups(hits.smiles),
            "median_tg_steering_c": float(hits.tg_steering_c.median()),
            "median_90_percent_range_c": float(2 * NormalDist().inv_cdf(0.95) * widening
                                               * hits.tg_steering_spread_c.median()),
            "whole_90_percent_range_passes": int((low >= goal["tg_min_c"]).sum()),
            "median_similarity_to_measured": float(hits.nearest_measured.median()),
            "unfamiliar": int((hits.nearest_measured < limit).sum())}


def meets(table, goal):
    return table[(table.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"])
                 & (table.tg_steering_c >= goal["tg_min_c"])]


def summarise(table, known, request, goal, widening=1.0):
    """Shares are out of every string written, unless the name says otherwise."""
    usable = table[table.smiles.notna()]
    unique = usable.drop_duplicates("identity")
    new = unique[~unique.identity.isin(known)]
    out = {"strings_written": len(table), "usable": len(usable), "unique": len(unique), "new": len(new),
           "usable_share": len(usable) / len(table), "unique_share": len(unique) / len(table),
           "new_share": len(new) / len(table),
           "problems": dict(Counter(table.problem[table.smiles.isna()]).most_common()),
           "median_hydrogen_mass_fraction": float(usable.hydrogen_mass_fraction.median()),
           "median_tg_steering_c": float(usable.tg_steering_c.median()),
           "median_similarity_to_measured": float(unique.nearest_measured.median()),
           "meeting_goal_by_steering_model": closer_look(meets(unique, goal), known, goal, widening)}
    if request:
        out["requested"] = {"hydrogen_mass_fraction": request[0], "tg_c": request[1]}
        out["hydrogen_mean_absolute_error"] = float((usable.hydrogen_mass_fraction - request[0]).abs().mean())
        out["tg_mean_absolute_error_c"] = float((usable.tg_steering_c - request[1]).abs().mean())
    return out


def main(version, seed=0, count=1000, workers=2):
    settings = config.load()
    folder = config.local_dir() / "generator" / f"{version}_seed{seed}"
    model, saved = generator.load(folder / "model.pt")
    labelled = pd.concat(load_polymers(settings["generator"][version]["parts"])[:2])
    widening = json.loads((config.ROOT / "results" / "tg_error_bars.json").read_text())["widening"]
    ask = settings["generator"]["request"]
    requests = {**REQUESTS, "goal": (ask["hydrogen_mass_fraction"], ask["tg_c"])}
    steering, tables, seconds = load_model("steering"), {}, {}
    with Pool(workers) as pool:
        for i, (name, request) in enumerate(requests.items()):
            start = time.time()
            strings = model.sample(count, request, seed=1000 * seed + i)
            seconds[name] = time.time() - start
            tables[name] = describe_all(strings, pool, steering)
            tables[name].to_csv(folder / f"samples_{name}.csv", index=False)
        usable = pd.concat(tables.values()).smiles.dropna()
        known = measured_identities() | already_in(pd.read_csv(config.data_path("pi1m")).SMILES.tolist(), usable, pool)
    result = {name: {**summarise(tables[name], known, request, settings["goal"], widening),
                     "seconds_to_write": seconds[name]} for name, request in requests.items()}
    out = {"version": version, "seed": seed, "training_polymers": saved["training_polymers"],
           "history": saved["history"], "requests": result,
           "pi1m_by_steering_model": {"polymers": len(labelled), "meeting_goal": len(meets(labelled, settings["goal"]))}}
    place = folder if version == "test_version" else config.ROOT / "results"     # test runs stay local
    path = place / f"generator_{version}_seed{seed}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    return out


def across_runs(values):
    """Average, lowest and highest of each number. `values` holds the same nested dict for each run."""
    if isinstance(values[0], dict):
        shared = [k for k in values[0] if all(k in v for v in values)]
        return {k: across_runs([v[k] for v in values]) for k in shared}
    return {"mean": sum(values) / len(values), "lowest": min(values), "highest": max(values)}


def combine(version):
    """One file with averages and ranges over every seed in the config. A missing seed is an error."""
    seeds, folder = config.load()["seeds"], config.ROOT / "results"
    runs = [json.loads((folder / f"generator_{version}_seed{s}.json").read_text()) for s in seeds]
    same = [{k: r[k] for k in ("version", "training_polymers", "pi1m_by_steering_model")} for r in runs]
    assert all(s == same[0] for s in same), "the runs were not trained or compared on the same polymers"
    asked = [{name: {k: v for k, v in r.items() if k not in ("problems", "requested", "seconds_to_write")}
              for name, r in run["requests"].items()} for run in runs]
    out = {**same[0], "seeds": seeds,
           "final_pass": across_runs([{k: r["history"][-1][k] for k in ("validation_loss", "validation_loss_no_request")}
                                      for r in runs]),
           "requests": across_runs(asked)}
    (folder / f"generator_{version}.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    if sys.argv[2:] == ["summary"]:
        print(json.dumps(combine(sys.argv[1]), indent=2))
    else:
        print(json.dumps(main(sys.argv[1], *map(int, sys.argv[2:4])), indent=2))
