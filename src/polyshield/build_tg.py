"""Build the two Tg models used with the generator.

steering   guides the generator. A Gaussian process on one half of the measured data
judge      scores the results. Trained on the other half, never used for guidance

No polymer in one half is a close relative of any polymer in the other (splits.halves).
Doubtful Tg values are left out of both, so the generator can't learn to exploit them.
Rule for the judge, set before its results were seen: use boosting, a different type from
the steering model, if its error is within 10% of the Gaussian process. Otherwise use a
Gaussian process too.
Run: python -m polyshield.build_tg
"""

import json
import pickle

import numpy as np
import pandas as pd

from . import config, splits, tg
from .compare_tg import errors, finding_hits, load_measured, prepared

JUDGE_TOLERANCE = 1.10


def fit(kind, x, y, sim, rows, seed=0):
    if kind == "gaussian":
        return tg.GaussianProcess(seed).fit(x[rows], y[rows], sim[np.ix_(rows, rows)])
    return tg.Trees(kind, seed).fit(x[rows], y[rows])


def predict(model, x, sim, rows, trained_on):
    if isinstance(model, tg.GaussianProcess):
        return model.predict(x[rows], sim[np.ix_(rows, trained_on)])
    return model.predict(x[rows])


def shared_errors(x, y, sim, first, group, kinds, folds=5):
    """Hold back whole groups from both halves and see if the two models err together."""
    fold = np.random.default_rng(0).integers(folds, size=group.max() + 1)[group]
    gaps = {k: np.empty(len(y)) for k in ["steering", *kinds]}
    for f in range(folds):
        held = np.flatnonzero(fold == f)
        a, b = np.flatnonzero(first & (fold != f)), np.flatnonzero(~first & (fold != f))
        gaps["steering"][held] = predict(fit("gaussian", x, y, sim, a), x, sim, held, a) - y[held]
        for k in kinds:
            gaps[k][held] = predict(fit(k, x, y, sim, b), x, sim, held, b) - y[held]
    return {k: {"mae": float(np.abs(gaps[k]).mean()),
                "error_correlation_with_steering": float(np.corrcoef(gaps[k], gaps["steering"])[0, 1])}
            for k in kinds}


def two_halves():
    """The measured data used for the two models, and the rows of the steering and judge halves."""
    settings = config.load()
    table = load_measured()
    data = prepared(table)
    keep = np.ones(len(table), bool)
    if not settings["tg_model"]["use_flagged_values"]:
        keep = (table.quality == "ok").to_numpy()
    table = table[keep]
    x, sim, y = data["x"][keep], data["similarity"][np.ix_(keep, keep)], table.tg_c.to_numpy()
    goal = settings["goal"]
    passes = ((table.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"]).to_numpy()
              & (y >= goal["tg_min_c"]))
    first = splits.halves(sim, settings["tg_model"]["halves_similarity"], passes)
    return table, x, sim, y, passes, first


def main():
    table, x, sim, y, passes, first = two_halves()
    hydrogen, goal = table.hydrogen_mass_fraction.to_numpy(), config.load()["goal"]
    limit = config.load()["tg_model"]["halves_similarity"]
    a, b = np.flatnonzero(first), np.flatnonzero(~first)

    trial = shared_errors(x, y, sim, first, splits.clusters(sim, limit), ["gaussian", "boosting"])
    judge_kind = ("boosting" if trial["boosting"]["mae"] <= JUDGE_TOLERANCE * trial["gaussian"]["mae"]
                  else "gaussian")
    steering, judge = fit("gaussian", x, y, sim, a), fit(judge_kind, x, y, sim, b)

    def test(model, rows, trained_on):
        out = pd.DataFrame({"measured": y[rows], "predicted": predict(model, x, sim, rows, trained_on),
                            "hydrogen": hydrogen[rows]})
        return {**errors(out), "hits": finding_hits(out, goal)}

    result = {
        "steering_polymers": len(a), "judge_polymers": len(b),
        "goal_polymers_in_each_half": [int(passes[a].sum()), int(passes[b].sum())],
        "highest_similarity_across_halves": float(sim[np.ix_(a, b)].max()),
        "judge_candidates": trial, "judge_type": judge_kind,
        "steering_tested_on_judge_half": test(steering, b, a),
        "judge_tested_on_steering_half": test(judge, a, b),
    }
    folder = config.local_dir() / "models"
    folder.mkdir(exist_ok=True)
    for name, model in (("steering", steering), ("judge", judge)):
        with open(folder / f"tg_{name}.pkl", "wb") as f:
            pickle.dump(model, f)
    path = config.ROOT / "results" / "tg_steering_and_judge.json"
    path.write_text(json.dumps(result, indent=2, default=float) + "\n")
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, default=float))
