import json

import numpy as np
import pandas as pd
import pytest

from polyshield import compare_search, config


def test_volume_of_simple_boxes():
    low = [0, 0, 0]
    assert compare_search.volume([[2, 3, 4]], low) == pytest.approx(24)
    assert compare_search.volume([[2, 3, 4], [1, 1, 1]], low) == pytest.approx(24)         # adds nothing
    assert compare_search.volume([[2, 1, 1], [1, 2, 1], [1, 1, 2]], low) == pytest.approx(4)
    assert compare_search.volume([[2, 3, 4], [5, 5, -1]], low) == pytest.approx(24)        # misses one goal
    assert compare_search.volume([], low) == 0


def test_volume_matches_random_counting():
    rng = np.random.default_rng(0)
    points, dots = rng.random((12, 3)), rng.random((200_000, 3))
    inside = np.zeros(len(dots), bool)
    for p in points:
        inside |= (dots <= p).all(1)
    assert compare_search.volume(points, [0, 0, 0]) == pytest.approx(inside.mean(), abs=0.005)


def test_beaten_means_no_better_on_any_goal():
    by = [[0.10, 250, 0.3]]
    assert compare_search.beaten([[0.09, 240, 0.3], [0.09, 240, 0.4], [0.10, 250, 0.3]], by).tolist() == [True, False, True]


def test_counts_use_every_string_and_the_right_rules():
    names = ["a", "a", None, "b", "c", "d", "e", "f"]
    table = pd.DataFrame({"smiles": [n and "*CC*" for n in names], "identity": names, "round": [1, 1, 1, 1, 2, 2, 2, 2]})
    hits = pd.DataFrame({
        "identity": ["a", "b", "c", "d", "e"], "round": [1, 1, 2, 2, 2],
        "hydrogen_mass_fraction": 0.09, "tg_c": [230.0, 230.0, 230.0, 230.0, 400.0],
        "aromatic_atom_fraction": [0.3, 0.3, 0.3, 0.1, 0.5], "nearest_judged": [0.5, 0.1, 0.5, 0.5, 0.5],
        "not_feasible": pd.Series([np.nan, np.nan, "high SA score", np.nan, np.nan], dtype=object)})
    front = np.array([[0.09, 250.0, 0.3]])
    out = compare_search.summarise(table, hits, measured={"z"}, known={"a"}, front=front)
    assert (out["strings_written"], out["usable"], out["different"], out["hits"]) == (8, 7, 6, 5)
    assert out["dependable_hits"] == 3                          # b is unfamiliar and c is not feasible
    assert out["dependable_hits_by_round"] == [1, 3] and out["dependable_hit_share"] == 3 / 8
    assert out["dependable_hits_not_in_pi1m"] == 2 and out["dependable_hits_with_all_three_goals"] == 2
    assert out["beyond_the_measured_front"] == 1                # a is beaten by the measured polymer
    assert out["front_volume_gain"] > 0
    assert compare_search.summarise(table, hits, {"a"}, set(), front)["dependable_hits"] == 2


def test_settings_are_the_ones_the_trial_picked():
    won = json.loads((config.ROOT / "results" / "search_settings.json").read_text())
    s = config.load()["loop"]
    for arm in ("conditioning_loop", "genetic"):
        assert len(won[arm]["tried"]) == len(s["trial"][arm])
        assert all(s[name] == value for name, value in won[arm]["won"].items())
