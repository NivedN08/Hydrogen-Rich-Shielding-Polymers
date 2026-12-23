"""Measure what a trained generator writes.

Every string counts, including unusable and repeated ones. Tg here is the steering
model's prediction, so it shows whether requests are followed, not whether leads are real.
Run: python -m polyshield.evaluate_generator test_version|mac_version [seed] [strings per request]
"""

import json
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import candidates, config, generator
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
    for name in ("hydrogen_mass_fraction", "aromatic_atom_fraction", "tg_steering_c", "tg_steering_spread_c"):
        table[name] = np.nan
    if good:
        x = np.stack([found[i][2] for i in good])
        tg, spread = steering.predict(x, spread=True)
        table.loc[good, ["hydrogen_mass_fraction", "aromatic_atom_fraction"]] = x[:, :2].astype(float)
        table.loc[good, "tg_steering_c"], table.loc[good, "tg_steering_spread_c"] = tg, spread
    return table


def summarise(table, known, request, goal):
    """Shares are out of every string written, unless the name says otherwise."""
    usable = table[table.smiles.notna()]
    unique = usable.drop_duplicates("identity")
    new = unique[~unique.identity.isin(known)]
    meets = (unique.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"]) & (
        unique.tg_steering_c >= goal["tg_min_c"])
    out = {"strings_written": len(table), "usable": len(usable), "unique": len(unique), "new": len(new),
           "usable_share": len(usable) / len(table), "unique_share": len(unique) / len(table),
           "new_share": len(new) / len(table),
           "problems": dict(Counter(table.problem[table.smiles.isna()]).most_common()),
           "median_hydrogen_mass_fraction": float(usable.hydrogen_mass_fraction.median()),
           "median_tg_steering_c": float(usable.tg_steering_c.median()),
           "unique_meeting_goal_by_steering_model": int(meets.sum())}
    if request:
        out["requested"] = {"hydrogen_mass_fraction": request[0], "tg_c": request[1]}
        out["hydrogen_mean_absolute_error"] = float((usable.hydrogen_mass_fraction - request[0]).abs().mean())
        out["tg_mean_absolute_error_c"] = float((usable.tg_steering_c - request[1]).abs().mean())
    return out


def main(version, seed=0, count=1000, workers=2):
    settings = config.load()
    folder = config.local_dir() / "generator" / f"{version}_seed{seed}"
    model, saved = generator.load(folder / "model.pt")
    known = set(load_polymers(settings["generator"][version]["parts"])[0].identity)
    ask = settings["generator"]["request"]
    requests = {**REQUESTS, "goal": (ask["hydrogen_mass_fraction"], ask["tg_c"])}
    steering, result = load_model("steering"), {}
    with Pool(workers) as pool:
        for i, (name, request) in enumerate(requests.items()):
            start = time.time()
            strings = model.sample(count, request, seed=1000 * seed + i)
            wrote = time.time() - start
            table = describe_all(strings, pool, steering)
            table.to_csv(folder / f"samples_{name}.csv", index=False)
            result[name] = {**summarise(table, known, request, settings["goal"]), "seconds_to_write": wrote}
    out = {"version": version, "seed": seed, "training_polymers": saved["training_polymers"],
           "history": saved["history"], "requests": result}
    place = folder if version == "test_version" else config.ROOT / "results"     # test runs stay local
    path = place / f"generator_{version}_seed{seed}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1], *map(int, sys.argv[2:4])), indent=2))
