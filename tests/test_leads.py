"""The lead rule must do what LEADS.md says, and the page must agree with the results."""

import json

import pandas as pd
import pytest

from polyshield import config, leads, scoring


def read(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def test_chance_uses_the_goal_and_the_widened_error_bars():
    assert leads.chance([200.0], [30.0])[0] == pytest.approx(0.5)
    one_step = 200 + scoring.widening() * 30
    assert leads.chance([one_step], [30.0])[0] == pytest.approx(0.8413, abs=1e-4)
    assert leads.chance([260.0, 260.0], [30.0, 60.0]).tolist() == sorted(leads.chance([260.0, 260.0], [30.0, 60.0]))[::-1]


def test_both_models_must_agree():
    table = pd.DataFrame({"tg_steering_c": [210, 190, 210, 210], "tg_c": [210, 210, 190, 210], "nearest_measured": [0.4, 0.4, 0.4, 0.2]})
    assert leads.both_models_agree(table).index.tolist() == [0]


def test_best_of_each_group_is_kept():
    table = pd.DataFrame({"smiles": ["*Oc1ccc(*)c(CC)c1", "*Oc1ccc(*)c(CCC)c1", "*CC*"], "identity": ["a", "b", "c"],
                          "chance": [0.81, 0.95, 0.85]})
    like = scoring.fingerprints(table.smiles)
    from rdkit import DataStructs
    close = DataStructs.TanimotoSimilarity(like[0], like[1]) >= 0.6
    kept = leads.one_per_group(table).identity.tolist()
    assert kept == (["b", "c"] if close else ["b", "c", "a"])


def test_page_agrees_with_the_settings_and_the_bar():
    page, c, r = (config.ROOT / "LEADS.md").read_text(), config.load(), read("lead_bar.json")
    limit, alike = c["leads"]["min_chance"], 1 - c["diversity"]["butina_distance_cutoff"]
    assert r["min_chance"] == limit
    names = {"random": "Random polymers", "rings": "New ring systems", "family": "New polymer families"}
    expected = [f"| {names[k]} | {r[k]['like_candidates']['called']:,} | {r[k]['like_candidates']['correct']:,} "
                f"({r[k]['like_candidates']['correct'] / r[k]['like_candidates']['called']:.0%}) |" for k in names]
    rich = [r[k]["hydrogen_rich"] for k in names]
    assert all(g["called"] == g["correct"] for g in rich)                       # "All of them passed"
    expected += [f"gave {rich[0]['called']}, {rich[1]['called']} and {rich[2]['called']} polymers", f"At least an {limit:.0%} chance",
                 f"Tg of at least {c['goal']['tg_min_c']:.0f} °C", f"similarity of {alike:.1f} or more", f"at least {c['tg_model']['unfamiliar_similarity']}.",
                 f"similarity of {leads.LIKE_CANDIDATES[0]} to {leads.LIKE_CANDIDATES[1]}", f"At most {c['leads']['checked_by_hand']} are checked"]
    assert not [text for text in expected if text not in page]
