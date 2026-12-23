"""LOOP.md must agree with the settings and the results files."""

import json

from polyshield import config


def read(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def test_page_agrees_with_the_settings():
    page, c = (config.ROOT / "LOOP.md").read_text(), config.load()
    s, goal, ask, alike = c["loop"], c["goal"], c["generator"]["request"], c["tg_model"]["unfamiliar_similarity"]
    expected = [
        f"{s['rounds'] * s['samples_per_round']:,} strings per seed, in {s['rounds']} rounds of {s['samples_per_round']:,}",
        f"Choose the {s['chosen']} best", f"mixed with {s['chosen'] * s['reminders']} ordinary PI1M",
        f"low end of the {s['error_bar']:.0%} range",
        f"similarity of {1 - c['diversity']['butina_distance_cutoff']:.1f} or more",
        f"similarity of at least {alike} to a polymer the steering model", f"similarity of at least {alike} to a polymer the judge",
        f"at least {goal['hydrogen_mass_fraction_min']:.0%} hydrogen and a Tg of at least {goal['tg_min_c']:.0f} °C",
        f"at least {goal['aromatic_atom_fraction_min']:.0%} aromatic atoms",
        f"asked for {ask['hydrogen_mass_fraction']:.0%} hydrogen and {ask['tg_c']:.0f} °C",
        f"{s['trial']['rounds'] * s['trial']['samples_per_round']:,} strings per option",
        *(f"| `{arm}` |" for arm in s["arms"]),
    ]
    assert len(c["seeds"]) == 3 and "with three seeds" in page
    assert not [text for text in expected if text not in page]


def test_page_agrees_with_the_feasibility_check():
    page, r = (config.ROOT / "LOOP.md").read_text(), read("feasibility.json")
    names = ["passing", "failing: unseen surroundings", "failing: unseen ring system", "failing: high SA score"]
    made, pi1m = (" | ".join(f"{r[k][n]:.0%}" for n in names) for k in ("measured_polymers_judged_by_the_others", "pi1m"))
    expected = [f"against the others | {made} |", f"PI1M, {r['pi1m']['polymers']:,} polymers | {pi1m} |",
                f"({r['sa_limit']:.2f} on a scale", f"{config.load()['feasibility']['sa_percentile']}% of measured polymers"]
    assert not [text for text in expected if text not in page]


def test_page_agrees_with_the_settings_trial():
    page, r = (config.ROOT / "LOOP.md").read_text(), read("search_settings.json")
    expected = []
    for t in r["conditioning_loop"]["tried"]:
        bold = "**" if {k: t[k] for k in ("learn_passes", "learn_rate")} == r["conditioning_loop"]["won"] else ""
        expected.append(f"| {bold}{t['learn_passes']} passes, rate {t['learn_rate']:.4f}{bold} | "
                        f"{bold}{t['median_cautious_tg_c']:.0f} °C{bold} |")
    for t in r["genetic"]["tried"]:
        bold = "**" if t["genetic_mutation_rate"] == r["genetic"]["won"]["genetic_mutation_rate"] else ""
        extra = " of children also edited" if bold else ""
        expected.append(f"| {bold}{t['genetic_mutation_rate']:.0%}{extra}{bold} | {bold}{t['median_cautious_tg_c']:.0f} °C{bold} |")
    assert not [text for text in expected if text not in page]
