"""The results on LOOP.md must agree with the results files, and the extra checks must count correctly."""

import json

import numpy as np
import pandas as pd
import pytest

from polyshield import config, search_checks


def read(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def span(n, digits=0, scale=1, unit=""):
    mean, low, high = (f"{scale * n[k]:,.{digits}f}" for k in ("mean", "lowest", "highest"))
    return mean + unit, f"({low}–{high})"


def row(cells):
    return "| " + " | ".join(cells) + " |"


def small(n):
    return f"{n:.1f}" if 0 < n < 1 else f"{n:,.0f}"


@pytest.fixture(scope="module")
def page():
    return (config.ROOT / "LOOP.md").read_text().replace("**", "")


def test_main_table(page):
    r, k = read("search.json"), read("search_checks.json")
    for arm, m in r["methods"].items():
        found, groups = m["dependable_hits"], k["methods"][arm]["groups_of_similar_structures"]
        both = [f"{small(n['mean'])} ({n['lowest']:,}–{n['highest']:,})" for n in (found, groups)]
        rest = [small(m[name]["mean"]) for name in ("dependable_hits_not_in_pi1m", "beyond_the_measured_front")]
        assert row([f"`{arm}`", *both, *rest]) in page
    s = r["screening_pi1m"]
    assert row(["Plain screening of PI1M", str(s["dependable_hits"]), "–", str(s["dependable_hits_not_in_pi1m"]),
                str(s["beyond_the_measured_front"])]) in page


def test_lead_and_shares(page):
    r = read("search.json")
    m = {arm: v["dependable_hits"] for arm, v in r["methods"].items()}
    best = m.pop("conditioning_loop")
    assert best["lowest"] > max(v["highest"] for v in m.values())       # "worst seed ... best seed of any other"
    share = {arm: f"{v['dependable_hit_share']['mean']:.1%} for `{arm}`" for arm, v in r["methods"].items()}
    gain = {arm: f"{v['front_volume_gain']['mean']:.0%}" for arm, v in r["methods"].items()}
    expected = [f"{share['conditioning_loop']}, {share['genetic']}, {share['loop']} and {share['conditioning']}",
                f"add {gain['conditioning_loop']} to the volume", f"{gain['loop']} for `loop`, {gain['genetic']} for `genetic`, "
                f"{gain['conditioning']} for `conditioning` and {r['screening_pi1m']['front_volume_gain']:.0%} for plain screening"]
    assert not [text for text in expected if text not in page]


def test_rounds_table(page):
    each = read("search.json")["each_seed"]
    for arm in ("conditioning_loop", "genetic", "loop", "conditioning"):
        by_round = np.mean([r["dependable_hits_by_round"] for r in each[arm]], axis=0)
        assert row([f"`{arm}`", *(f"{by_round[i - 1]:,.0f}" for i in (1, 5, 10))]) in page


def test_stricter_checks(page):
    k = read("search_checks.json")
    m, arms = k["methods"], ("conditioning_loop", "genetic", "loop")
    lines = {"Tg of at least 250 °C": ("tg_at_least_250_c",), "Similarity of at least 0.40": ("similarity_at_least_0.40",),
             "Hydrogen of at least 9%": ("hydrogen_at_least_9%",),
             "Room for the bonds to form": ("room_for_bonds_to_form",),
             "Groups of similar structures, with room": ("groups_with_room",),
             "Share of the different polymers written": ("share_of_different_polymers", 1, 100, "%")}
    for name, (key, *form) in lines.items():
        assert row([name, *(" ".join(span(m[arm][key], *form)) for arm in arms)]) in page
    best, judge = m["conditioning_loop"], read("tg_steering_and_judge.json")
    hits = judge["judge_tested_on_steering_half"]["hits"]
    together = sum(r["dependable_hits"] for r in k["each_seed"]["conditioning_loop"])
    sure = sum(r["steering_low_end_passes_too"] for r in k["each_seed"]["conditioning_loop"])
    overlap = next(c for name, c in judge["judge_candidates"].items() if name == judge["judge_type"])
    pi1m, listed = k["every_labelled_pi1m_polymer"], read("search.json")["screening_pi1m"]["hits"]
    expected = [
        f"Only {sure} of the {together:,} hits", f"said {hits['predicted_to_pass']} meet the goal and {hits['correct']} of them did",
        f"correlation {overlap['error_correlation_with_steering']:.2f}",
        f"has {best['median_hydrogen_mass_fraction']['mean']:.1%} hydrogen and a predicted Tg of {best['median_tg_c']['mean']:.0f} °C, "
        f"and a similarity of {best['median_similarity']['mean']:.2f}",
        f"Only {k['measured_polymers_meeting_all_three_goals']} measured polymers meet all three",
        f"about {best['unbeaten_on_hydrogen_and_tg_alone']['mean']:.0f} of the {best['dependable_hits']['mean']:,.0f} dependable hits",
        f"all {pi1m['polymers']:,} labelled PI1M polymers", f"only from {listed} to {pi1m['hits']}",
        f"({m['loop']['last_round_share']['mean']:.0%} and {best['last_round_share']['mean']:.0%} of strings)"]
    share = {arm: m[arm]["room_for_bonds_to_form"]["mean"] / m[arm]["dependable_hits"]["mean"] for arm in arms}
    times = {k: best[k]["mean"] / m["genetic"][k]["mean"] for k in ("dependable_hits", "room_for_bonds_to_form", "groups_with_room")}
    expected += [f"Only {share['conditioning_loop']:.0%} of its hits have room for their bonds to form, against {share['genetic']:.0%}",
                 f"about {times['room_for_bonds_to_form']:.1f} times as many as the genetic method instead of {times['dependable_hits']:.1f}, "
                 f"though still {times['groups_with_room']:.1f} times as many different groups"]
    assert not [text for text in expected if text not in page]


def test_extra_checks_count_correctly():
    hits = pd.DataFrame({
        "smiles": ["*CC*", "*CC(C)*", "*Oc1ccccc1*"], "identity": ["a", "b", "c"], "round": [1, 2, 2],
        "hydrogen_mass_fraction": [0.095, 0.085, 0.085], "tg_c": [260.0, 210.0, 230.0], "nearest_judged": [0.45, 0.31, 0.2],
        "not_feasible": [None, None, None], "tg_steering_c": [400.0, 190.0, 210.0], "tg_steering_spread_c": [10.0, 40.0, 40.0]})
    measured = pd.DataFrame({"hydrogen_mass_fraction": [0.09], "tg_c": [240.0]})
    sure = search_checks.dependable(hits, known=set())
    assert sure.identity.tolist() == ["a", "b"] and search_checks.dependable(hits, {"a"}).identity.tolist() == ["b"]
    out = search_checks.check(sure, measured, last_round=2, per_round=10)
    assert out["tg_at_least_250_c"] == out["hydrogen_at_least_9%"] == out["similarity_at_least_0.40"] == 1
    assert out["steering_model_agrees"] == out["steering_low_end_passes_too"] == 1
    assert out["unbeaten_on_hydrogen_and_tg_alone"] == 1            # a beats the measured one, b does not
    assert out["last_round_share"] == 0.1 and "median_tg_c" not in out
