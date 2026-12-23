"""GENERATOR.md must agree with the results files."""

import json

from polyshield import config


def test_page_agrees_with_the_results():
    page = (config.ROOT / "GENERATOR.md").read_text()
    run, bars = (json.loads((config.ROOT / "results" / f).read_text())
                 for f in ("generator_mac_version_seed0.json", "tg_error_bars.json"))
    asked, trust = run["requests"], bars["goal_predictions"]
    row = {name: [f"{r['usable_share']:.1%}", f"{r['new_share']:.1%}", f"{r['median_hydrogen_mass_fraction']:.1%}",
                  f"{r['median_tg_steering_c']:.0f} °C"] for name, r in asked.items()}
    hits = asked["goal"]["meeting_goal_by_steering_model"]
    tests = {k: [sum(t[c] for t in trust[k].values()) for c in ("correct", "predicted_to_pass")] for k in trust}
    expected = [
        f"Trained on {run['training_polymers']:,} polymers",
        "| Nothing | " + " | ".join(row["none"]) + " |",
        "| 7% hydrogen, 70 °C | " + " | ".join(row["ordinary"]) + " |",
        "| 10% hydrogen, 0 °C | " + " | ".join(row["hydrogen_rich"]) + " |",
        "| 5% hydrogen, 230 °C | " + " | ".join(row["heat_resistant"]) + " |",
        "230 °C** | " + " | ".join(f"**{v}**" for v in row["goal"]) + " |",
        f"{hits['polymers']} of 1,000 strings are different polymers",
        f"{run['pi1m_by_steering_model']['meeting_goal']} of the {run['pi1m_by_steering_model']['polymers']:,} labelled",
        f"{hits['unfamiliar']} of the {hits['polymers']} have a similarity below "
        f"{config.load()['tg_model']['unfamiliar_similarity']} ",
        "only {} of {} unfamiliar".format(*tests["unfamiliar"]), "{} of {} familiar".format(*tests["familiar"]),
        f"range is {hits['median_90_percent_range_c']:.0f} °C from end to end",
        f"into {hits['groups']} groups", f"{hits['new']} of them are new",
    ]
    assert all(r["strings_written"] == 1000 for r in asked.values())
    assert asked["none"]["meeting_goal_by_steering_model"]["polymers"] == 0
    assert hits["whole_90_percent_range_passes"] == 0
    assert not [text for text in expected if text not in page]
