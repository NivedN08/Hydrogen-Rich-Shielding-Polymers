"""TG_MODEL.md must agree with the results files."""

import json

from polyshield import config


def load(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def test_page_agrees_with_the_results():
    page = (config.ROOT / "TG_MODEL.md").read_text()
    c, bars, two, data = (load(n) for n in ("tg_comparison.json", "tg_error_bars.json",
                                            "tg_steering_and_judge.json", "measured_tg_summary.json"))
    tests = ("random", "rings", "family")
    row = {m: [f"{c[m][t]['mae']:.1f}" for t in tests] for m in ("forest_v1", "boosting", "gaussian")}
    gp = c["gaussian"]
    hits = {t: gp[t]["hits"] for t in tests}
    families = {name: f["mae"] for name, f in gp["family"]["families"].items()}
    best, worst = min(families, key=families.get), max(families, key=families.get)
    assert best.startswith("Polyketones") and worst.startswith("Polysulfones")
    flagged = c["effect_of_flagged_values"]
    assert abs(flagged["trained_with_flagged"]["random"]["mae"]
               - flagged["trained_without_flagged"]["random"]["mae"]) < 0.1
    trial = two["judge_candidates"]
    expected = [
        f"{data['polymers_used']:,} polymers with measured",
        "| " + " | ".join(row["forest_v1"]) + " |",
        "| " + " | ".join(row["boosting"]) + " |",
        "| " + " | ".join(f"**{v}**" for v in row["gaussian"]) + " |",
        f"Gaussian process is {gp['random']['r2']:.2f}", f"together. R² is {gp['rings']['r2']:.2f}",
        f"in turn. R² is {gp['family']['r2']:.2f}", f"for {len(families)} families",
        f"error of {gp['family']['mae_of_guessing_the_mean']:.1f} °C",
        f"from {families[best]:.1f} °C", f"to {families[worst]:.1f} °C",
        f"Only {data['meeting_goal']} measured",
        f"Of the {data['meeting_goal_not_flagged']} with no doubt over their values, "
        f"{data['meeting_goal_not_flagged_polynorbornene']} are",
        f"three seeds) | {hits['random']['predicted_to_pass']:.1f} | {hits['random']['correct']:.1f} | 32",
        f"three seeds) | {hits['rings']['predicted_to_pass']:.1f} | {hits['rings']['correct']:.1f} | 32",
        f"families | {hits['family']['predicted_to_pass']} | {hits['family']['correct']} | 32",
        f"{-hits['random']['passing_bias']:.0f} °C too low",
        f"held back | {bars['random']['coverage']['90%']:.0%}", f"ring systems | {bars['rings']['coverage']['90%']:.0%}",
        f"New polymer families | {bars['family']['coverage']['90%']:.0%}",
        f"widened by {bars['widening']:.2f} | {bars['family_after_widening']['90%']:.0%}",
        f"{data['flagged_to_check']} polymers have",
        f"{two['steering_polymers']:,} polymers | {two['steering_tested_on_judge_half']['mae']:.1f} °C",
        f"{two['judge_polymers']:,} polymers | {two['judge_tested_on_steering_half']['mae']:.1f} °C",
        f"was {trial['boosting']['mae'] / trial['gaussian']['mae'] - 1:.0%} higher",
        f"correlation of {trial['boosting']['error_correlation_with_steering']:.2f}",
    ]
    assert two["goal_polymers_in_each_half"] == [12, 12] and data["meeting_goal_and_flagged_to_check"] == 8
    assert two["judge_type"] == "boosting"
    assert two["highest_similarity_across_halves"] < config.load()["tg_model"]["halves_similarity"]
    assert not [text for text in expected if text not in page]
