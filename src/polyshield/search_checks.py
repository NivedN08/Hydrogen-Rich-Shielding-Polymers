"""Does the comparison of methods hold up under stricter counting?

These checks were written after the results were known. They test the main result and never
replace it, and they use the predictions already saved by compare_search.py.
Run: python -m polyshield.search_checks
"""

import json
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import config, scoring
from .build_tg import two_halves
from .evaluate_generator import across_runs, groups, measured_identities
from .label_pi1m import folders
from .leads import has_room

SIMILARITIES = (0.35, 0.40, 0.50)       # stricter than the 0.3 used for a dependable hit
HOTTER_C, RICHER = 250.0, 0.09          # stricter than the goal of 200 °C and 8% hydrogen


def unbeaten(rows, measured):
    """How many rows no measured polymer matches or beats on both hydrogen and Tg."""
    by = measured[["hydrogen_mass_fraction", "tg_c"]].to_numpy(float)
    return sum(not (by >= point).all(1).any() for point in rows[["hydrogen_mass_fraction", "tg_c"]].to_numpy(float))


def dependable(hits, known):
    """The same rule as compare_search.summarise."""
    limit = config.load()["tg_model"]["unfamiliar_similarity"]
    return hits[~hits.identity.isin(known) & (hits.nearest_judged >= limit) & hits.not_feasible.isna()]


def check(sure, measured, last_round, per_round, run=map):
    """Counts of dependable hits under each stricter rule."""
    roomy = sure[np.array(list(run(has_room, sure.smiles)), dtype=bool)]
    low = scoring.cautious_tg(sure.tg_steering_c, sure.tg_steering_spread_c)
    out = {"dependable_hits": len(sure), "groups_of_similar_structures": groups(sure.smiles) if len(sure) else 0,
           f"tg_at_least_{HOTTER_C:.0f}_c": int((sure.tg_c >= HOTTER_C).sum()),
           f"hydrogen_at_least_{RICHER:.0%}": int((sure.hydrogen_mass_fraction >= RICHER).sum()),
           **{f"similarity_at_least_{s:.2f}": int((sure.nearest_judged >= s).sum()) for s in SIMILARITIES},
           "room_for_bonds_to_form": len(roomy), "groups_with_room": groups(roomy.smiles) if len(roomy) else 0,
           "steering_model_agrees": int((sure.tg_steering_c >= config.load()["goal"]["tg_min_c"]).sum()),
           "steering_low_end_passes_too": int((low >= config.load()["goal"]["tg_min_c"]).sum()),
           "unbeaten_on_hydrogen_and_tg_alone": unbeaten(sure, measured),
           "last_round_share": float((sure["round"] == last_round).sum() / per_round)}
    if len(sure) >= 10:                                     # a median of a handful would mislead
        out |= {"median_hydrogen_mass_fraction": float(sure.hydrogen_mass_fraction.median()),
                "median_tg_c": float(sure.tg_c.median()), "median_similarity": float(sure.nearest_judged.median())}
    return out


def every_labelled_pi1m(shortlist, known):
    """The judge's hits among all labelled PI1M polymers, with no limit on how many are scored."""
    goal, (labels, judged) = config.load()["goal"], folders()
    names = sorted(f.name for f in labels.glob("*.csv"))
    table = pd.concat([pd.read_csv(labels / n).merge(pd.read_csv(judged / n).drop_duplicates("identity"), on="identity")
                       for n in names], ignore_index=True).drop_duplicates("identity")
    hits = table[(table.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"])
                 & (table.tg_judge_c >= goal["tg_min_c"]) & ~table.identity.isin(known)]
    return {"polymers": len(table), "hits": len(hits), "hits_missed_by_the_shortlist": int((~hits.identity.isin(shortlist)).sum())}


def main(version="mac_version", workers=3):
    c, known, measured = config.load(), measured_identities(), two_halves()[0]
    where, s, goal = config.local_dir() / "loop" / version, c["loop"], c["goal"]
    good = measured[(measured.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"]) & (measured.tg_c >= goal["tg_min_c"])]
    main_result = json.loads((config.ROOT / "results" / "search.json").read_text())["each_seed"]
    each, repeats = {}, {}
    with Pool(workers) as pool:
        for arm in s["arms"]:
            sure = [dependable(pd.read_csv(where / f"hits_{arm}_seed{seed}.csv"), known) for seed in c["seeds"]]
            each[arm] = [{**check(h, measured, s["rounds"], s["samples_per_round"], pool.map),
                          "share_of_different_polymers": len(h) / r["different"]} for h, r in zip(sure, main_result[arm], strict=True)]
            assert [r["dependable_hits"] for r in each[arm]] == [r["dependable_hits"] for r in main_result[arm]]
            seen = pd.concat(sure).identity.value_counts()
            repeats[arm] = {"different_polymers": len(seen), "found_by_more_than_one_seed": int((seen > 1).sum())}
    out = {"version": version, "measured_polymers_meeting_the_goal": len(good),
           "measured_polymers_meeting_all_three_goals": int((good.aromatic_atom_fraction >= goal["aromatic_atom_fraction_min"]).sum()),
           "methods": {arm: across_runs(rows) for arm, rows in each.items()}, "all_seeds_together": repeats, "each_seed": each,
           "every_labelled_pi1m_polymer": every_labelled_pi1m(set(pd.read_csv(where / "hits_screening_pi1m.csv").identity), known)}
    (config.ROOT / "results" / "search_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    found = main()
    table = pd.DataFrame({arm: {k: v["mean"] for k, v in rows.items()} for arm, rows in found["methods"].items()})
    print(table.map(lambda v: "" if np.isnan(v) else f"{v:.4g}").to_string())
    print(json.dumps({k: found[k] for k in ("measured_polymers_meeting_the_goal", "measured_polymers_meeting_all_three_goals",
                                            "all_seeds_together", "every_labelled_pi1m_polymer")}, indent=2))
