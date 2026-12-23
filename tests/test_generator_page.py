"""GENERATOR.md must agree with the results files."""

import json

from polyshield import config
from polyshield.evaluate_generator import across_runs


def read(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def span(number, scale, digits, unit):
    """An average with its lowest and highest, as written on the page."""
    mean, low, high = (f"{scale * number[k]:.{digits}f}" for k in ("mean", "lowest", "highest"))
    return f"{mean}{unit} ({low}–{high})"


def test_summary_agrees_with_each_run():
    runs, both = [read(f"generator_mac_version_seed{s}.json") for s in (0, 1, 2)], read("generator_mac_version.json")
    assert both["seeds"] == [r["seed"] for r in runs] == config.load()["seeds"]
    for name, asked in both["requests"].items():
        for number in ("usable", "new", "median_tg_steering_c"):
            each = [r["requests"][name][number] for r in runs]
            assert asked[number] == {"mean": sum(each) / 3, "lowest": min(each), "highest": max(each)}


def test_average_covers_only_shared_numbers():
    found = across_runs([{"a": 1, "b": {"c": 2}}, {"a": 4, "b": {"c": 4, "d": 9}}])
    assert found == {"a": {"mean": 2.5, "lowest": 1, "highest": 4}, "b": {"c": {"mean": 3, "lowest": 2, "highest": 4}}}


def test_page_agrees_with_the_results():
    page = (config.ROOT / "GENERATOR.md").read_text()
    both, trust = read("generator_mac_version.json"), read("tg_error_bars.json")["goal_predictions"]
    asked, pi1m = both["requests"], both["pi1m_by_steering_model"]
    row = {name: [span(r["usable_share"], 100, 1, "%"), span(r["new_share"], 100, 1, "%"),
                  span(r["median_hydrogen_mass_fraction"], 100, 1, "%"), span(r["median_tg_steering_c"], 1, 0, " °C")]
           for name, r in asked.items()}
    runs = [read(f"generator_mac_version_seed{s}.json")["requests"] for s in both["seeds"]]
    hits = asked["goal"]["meeting_goal_by_steering_model"]
    total, unfamiliar = (sum(r["goal"]["meeting_goal_by_steering_model"][k] for r in runs)
                         for k in ("polymers", "unfamiliar"))
    tests = {k: [sum(t[c] for t in trust[k].values()) for c in ("correct", "predicted_to_pass")] for k in trust}
    expected = [
        f"the same {both['training_polymers']:,} polymers",
        "| Nothing | " + " | ".join(row["none"]) + " |",
        "| 7% hydrogen, 70 °C | " + " | ".join(row["ordinary"]) + " |",
        "| 10% hydrogen, 0 °C | " + " | ".join(row["hydrogen_rich"]) + " |",
        "| 5% hydrogen, 230 °C | " + " | ".join(row["heat_resistant"]) + " |",
        "230 °C** | " + " | ".join(f"**{v}**" for v in row["goal"]) + " |",
        f"an average of {hits['polymers']['mean']:.0f} of 1,000 strings "
        f"({hits['polymers']['lowest']}–{hits['polymers']['highest']})",
        f"{pi1m['meeting_goal']} of the {pi1m['polymers']:,} labelled",
        f"{unfamiliar} of the {total} have a similarity below {config.load()['tg_model']['unfamiliar_similarity']} ",
        "only {} of {} unfamiliar".format(*tests["unfamiliar"]), "{} of {} familiar".format(*tests["familiar"]),
        f"range is {hits['median_90_percent_range_c']['mean']:.0f} °C from end to end", f"None of the {total} has",
        f"into {hits['groups']['mean']:.0f} groups", f"{hits['new']['mean']:.0f} of them are new",
    ]
    assert all(r["strings_written"] == 1000 for run in runs for r in run.values())
    assert asked["none"]["meeting_goal_by_steering_model"]["polymers"]["highest"] == 0
    assert hits["whole_90_percent_range_passes"]["highest"] == 0
    assert not [text for text in expected if text not in page]
