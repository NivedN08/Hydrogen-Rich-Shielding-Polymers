"""Test the three Tg models on three kinds of split.

Run:  python -m polyshield.compare_tg forest_v1   (then boosting, then gaussian)
      python -m polyshield.compare_tg gaussian --without-flagged
      python -m polyshield.compare_tg summary
Predictions for each polymer stay in local/ because PolyInfo data can't be shared.
Only averages go in results/tg_comparison.json and results/tg_error_bars.json.
"""

import json
import sys
from statistics import NormalDist

import numpy as np
import pandas as pd

from . import config, features, splits, tg

MODELS = ["forest_v1", "boosting", "gaussian"]


def load_measured():
    """The measured polymers that passed the quality rules."""
    table = pd.read_csv(config.local_dir() / "measured_tg.csv")
    return table[table.quality != "drop"].reset_index(drop=True)


def prepared(table):
    """Features, v1 descriptors, similarities and ring sets, cached in local/."""
    path = config.local_dir() / "tg_features.npz"
    settings = config.load()["tg_model"]
    tag = json.dumps([features.CHAIN_NAMES, settings["fingerprint_radius"], settings["fingerprint_bits"]])
    if path.exists():
        saved = np.load(path)
        if str(saved["tag"]) == tag and list(saved["smiles"]) == list(table.smiles):
            return saved
    x = features.table(table.smiles)
    if np.isnan(x).any():
        raise ValueError("some measured polymers have no features")
    np.savez(path, tag=tag, smiles=table.smiles.to_numpy(str), x=x, v1=features.descriptors_v1(table.smiles),
             similarity=tg.similarity(x, x), rings=np.array([features.ring_set(s) for s in table.smiles]))
    return np.load(path)


def all_splits(table, ring_sets):
    settings = config.load()
    for seed in settings["seeds"]:
        for number, (_, train, test) in enumerate(splits.random(len(table), settings["tg_model"]["folds"], seed)):
            yield "random", seed, str(number), train, test
        for number, (_, train, test) in enumerate(splits.rings(ring_sets, settings["tg_model"]["folds"], seed)):
            yield "rings", seed, str(number), train, test
    for name, train, test in splits.family(table.polymer_class):
        yield "family", 0, name, train, test


def run(model, drop_flagged=False):
    """Predict every test set. With drop_flagged, doubtful values are left out of training."""
    table = load_measured()
    data = prepared(table)
    y, sim = table.tg_c.to_numpy(), data["similarity"]
    x = data["v1"] if model == "forest_v1" else data["x"]
    flagged = (table.quality == "check").to_numpy()
    path = config.local_dir() / f"tg_predictions_{model}{'_unflagged' if drop_flagged else ''}.csv"
    done = set()
    if path.exists():
        old = pd.read_csv(path, dtype={"part": str})
        done = set(zip(old.split, old.seed, old.part))
    for split, seed, part, train, test in all_splits(table, data["rings"]):
        if (split, seed, part) in done or (drop_flagged and split == "family"):
            continue
        if drop_flagged:
            train = train[~flagged[train]]
        spread = np.nan
        across = sim[np.ix_(test, train)]
        if model == "gaussian":
            fitted = tg.GaussianProcess(seed).fit(x[train], y[train], sim[np.ix_(train, train)])
            predicted, spread = fitted.predict(x[test], across, spread=True)
        else:
            predicted = tg.Trees(model, seed).fit(x[train], y[train]).predict(x[test])
        out = pd.DataFrame({
            "split": split, "seed": seed, "part": part, "row": test, "measured": y[test],
            "predicted": predicted, "spread": spread, "guess": y[train].mean(),
            "nearest": across.max(1), "hydrogen": table.hydrogen_mass_fraction.to_numpy()[test]})
        out.to_csv(path, mode="a", header=not path.exists(), index=False)
        print(model, split, seed, part, round(abs(out.predicted - out.measured).mean(), 1), flush=True)


def errors(rows):
    gap = rows.predicted - rows.measured
    return {"polymers": len(rows), "mae": gap.abs().mean(), "rmse": (gap ** 2).mean() ** 0.5,
            "bias": gap.mean(),
            "r2": 1 - (gap ** 2).sum() / ((rows.measured - rows.measured.mean()) ** 2).sum()}


def finding_hits(rows, goal):
    """Among hydrogen-rich polymers, how well does 'predicted to pass' match 'passes'?"""
    rich = rows[rows.hydrogen >= goal["hydrogen_mass_fraction_min"]]
    passes, called = rich.measured >= goal["tg_min_c"], rich.predicted >= goal["tg_min_c"]
    both = int((passes & called).sum())
    return {"hydrogen_rich": len(rich), "hydrogen_rich_mae": (rich.predicted - rich.measured).abs().mean(),
            "passing": int(passes.sum()), "predicted_to_pass": int(called.sum()), "correct": both,
            "passing_mae": (rich.predicted - rich.measured)[passes].abs().mean(),
            "passing_bias": (rich.predicted - rich.measured)[passes].mean()}


def average(list_of_dicts):
    return {k: float(np.mean([d[k] for d in list_of_dicts])) for k in list_of_dicts[0]}


def summarise(rows, goal):
    out = {}
    for split in ("random", "rings"):
        seeds = [r for _, r in rows[rows.split == split].groupby("seed")]
        per_seed = [errors(r) for r in seeds]
        out[split] = {**average(per_seed), "mae_lowest_seed": min(e["mae"] for e in per_seed),
                      "mae_highest_seed": max(e["mae"] for e in per_seed),
                      "hits": average([finding_hits(r, goal) for r in seeds])}
    held = rows[rows.split == "family"]
    per_family = {name: errors(r) for name, r in held.groupby("part")}
    # A polymer with several labels is predicted once per label; average those first.
    once = held.groupby("row")[["measured", "predicted", "guess", "hydrogen"]].mean()
    out["family"] = {**errors(once), "mean_of_family_maes": float(np.mean([e["mae"] for e in per_family.values()])),
                     "mae_of_guessing_the_mean": float((once.guess - once.measured).abs().mean()),
                     "hits": finding_hits(once, goal), "families": per_family}
    return out


def coverage(rows, widen=1.0):
    """Share of measured values inside the model's 50%, 80%, 90% and 95% ranges."""
    ratio = (rows.predicted - rows.measured).abs() / (rows.spread * widen)
    return {f"{level}%": float((ratio <= NormalDist().inv_cdf(0.5 + level / 200)).mean())
            for level in (50, 80, 90, 95)}


def widening(rows, level=0.90):
    """How many times wider the error bars must be for `level` of values to fall inside."""
    ratio = (rows.predicted - rows.measured).abs() / rows.spread
    return float(ratio.quantile(level) / NormalDist().inv_cdf(0.5 + level / 2))


def error_bars(rows):
    """Check the raw error bars, then widen them using held-out families.

    The widening is tested fairly: each family is checked with a factor fitted on the others.
    """
    out = {split: {"coverage": coverage(rows[rows.split == split]),
                   "median_spread": float(rows[rows.split == split].spread.median())}
           for split in ("random", "rings", "family")}
    held = rows[rows.split == "family"]
    parts = {name: r for name, r in held.groupby("part")}
    checked = []
    for name, r in parts.items():
        factor = widening(held[held.part != name])
        checked.append(r.assign(spread=r.spread * factor))
    out["widening"] = widening(held)
    out["family_after_widening"] = coverage(pd.concat(checked))
    rich = held[held.hydrogen >= config.load()["goal"]["hydrogen_mass_fraction_min"]]
    out["family_hydrogen_rich_after_widening"] = coverage(rich, out["widening"])
    bins = pd.cut(rows.nearest, [0, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0])
    out["error_by_similarity_to_training_data"] = {
        str(b): {"predictions": len(r), "mae": float((r.predicted - r.measured).abs().mean()),
                 "median_spread": float(r.spread.median())}
        for b, r in rows.groupby(bins, observed=True)}
    out["goal_predictions"] = goal_predictions(rows)
    return out


def goal_predictions(rows):
    """Of the polymers predicted to meet the goal, how many really do, near and far from known ones.

    Each polymer counts once per test, by its average prediction there, however many seeds it was in.
    """
    settings = config.load()
    goal, limit = settings["goal"], settings["tg_model"]["unfamiliar_similarity"]
    out = {}
    for split in ("random", "rings", "family"):
        one = rows[rows.split == split].groupby("row")[["measured", "predicted", "nearest", "hydrogen"]].mean()
        called = one[(one.hydrogen >= goal["hydrogen_mass_fraction_min"]) & (one.predicted >= goal["tg_min_c"])]
        for name, part in (("unfamiliar", called[called.nearest < limit]), ("familiar", called[called.nearest >= limit])):
            out.setdefault(name, {})[split] = {"predicted_to_pass": len(part),
                                               "correct": int((part.measured >= goal["tg_min_c"]).sum())}
    return out


def effect_of_flagged(goal):
    """Same test polymers, with and without the doubtful values in training."""
    ok = np.flatnonzero((load_measured().quality != "check").to_numpy())
    out = {}
    for name, end in (("trained_with_flagged", ""), ("trained_without_flagged", "_unflagged")):
        rows = pd.read_csv(config.local_dir() / f"tg_predictions_gaussian{end}.csv", dtype={"part": str})
        rows = rows[rows.row.isin(ok) & rows.split.isin(["random", "rings"])]
        out[name] = {split: {**average([errors(r) for _, r in rows[rows.split == split].groupby("seed")]),
                             "hits": average([finding_hits(r, goal)
                                              for _, r in rows[rows.split == split].groupby("seed")])}
                     for split in ("random", "rings")}
    return out


def summary():
    goal = config.load()["goal"]
    out = {}
    for model in MODELS:
        rows = pd.read_csv(config.local_dir() / f"tg_predictions_{model}.csv", dtype={"part": str})
        out[model] = summarise(rows, goal)
        if model == "gaussian":
            bars = error_bars(rows)
    out["effect_of_flagged_values"] = effect_of_flagged(goal)
    results = config.ROOT / "results"
    (results / "tg_comparison.json").write_text(json.dumps(out, indent=2, default=float) + "\n")
    (results / "tg_error_bars.json").write_text(json.dumps(bars, indent=2) + "\n")
    return out


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        found = summary()
        for model in MODELS:
            print(model, {k: round(v["mae"], 1) for k, v in found[model].items()})
    else:
        run(sys.argv[1], drop_flagged="--without-flagged" in sys.argv)
